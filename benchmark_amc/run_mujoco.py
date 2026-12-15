"""AMC 2024 benchmark. Run after run_reference.m."""

import csv
import hashlib
import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace

runtime = Path(os.getenv("LOCALAPPDATA", "")) / "MuJoCo" / "dualcrane-runtime"
if runtime.is_dir():
    sys.path.insert(0, str(runtime))

import mujoco as mj
import numpy as np


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "output"
P = SimpleNamespace(**json.loads((ROOT / "config.json").read_text()))
NATIVE_STEP = 0.00025


def tips(q):
    q = np.asarray(q)
    t1, t2, p1, p2 = np.moveaxis(q[..., :4], -1, 0)
    left = P.L * np.stack((np.cos(t1)*np.cos(p1), np.cos(t1)*np.sin(p1), np.sin(t1)), -1)
    right = P.L * np.stack((-np.cos(t2)*np.cos(p2), np.cos(t2)*np.sin(p2), np.sin(t2)), -1)
    return left, right + [P.s, 0, 0]


def linkage(q):
    """Map four boom angles and cable-1 swing into native mechanism joints."""
    left, right = tips(q)
    x, y, z = np.moveaxis(right-left, -1, 0)
    span = np.hypot(x, y)
    alpha = q[..., 4]
    ax, az = P.l*np.sin(alpha), -P.l*np.cos(alpha)
    dx, dz = span-ax, z-az
    separation = np.hypot(dx, dz)
    projection = ((2*P.w)**2 - P.l**2 + separation**2)/(2*separation)
    height_sq = (2*P.w)**2-projection**2
    if np.any(height_sq <= 0) or np.any(span < 1e-8):
        raise ValueError("Cable closure is singular or infeasible")
    h = np.sqrt(height_sq)
    beta = np.arctan2((projection*dz-h*dx)/separation,
                     (projection*dx+h*dz)/separation)
    return np.column_stack((left, np.arctan2(y, x), alpha, beta-alpha))


def derivatives(mapping, q, v):
    """Central first derivatives and directional second derivative."""
    epsilon = 2e-5
    directional_step = 2e-4 / max(1.0, float(np.linalg.norm(v)))
    basis = np.eye(len(q))*epsilon
    samples = mapping(np.vstack((q, q+basis, q-basis,
                                 q+directional_step*v, q-directional_step*v)))
    n = len(q)
    first = (samples[1:n+1]-samples[n+1:2*n+1]).T/(2*epsilon)
    second = (samples[-2]+samples[-1]-2*samples[0])/directional_step**2
    return samples[0], first, second


def command(t, knots):
    dt = P.knot_interval_s
    interval = min(len(knots)-2, max(0, int(t/dt)))
    s = np.clip(t/dt-interval, 0, 1)
    delta = knots[interval+1]-knots[interval]
    return (knots[interval]+(10*s**3-15*s**4+6*s**5)*delta,
            (30*s**2-60*s**3+30*s**4)*delta/dt,
            (60*s-180*s**2+120*s**3)*delta/dt**2)


def make_models():
    # The paper puts the pivot plane at z=0 and the hanging load below that plane.
    # Small inertias regularize the massless linkage bodies for the MJCF compiler.
    tiny = '<inertial pos="0 0 0" mass="1e-9" diaginertia="1e-10 1e-10 1e-10"/>'
    slides = ''.join(f'<joint type="slide" axis="{a}"/>' for a in ("1 0 0","0 1 0","0 0 1"))
    load = (f'<inertial pos="{P.w} 0 {-P.d}" mass="{P.m}" '
            'diaginertia="1e-9 1e-9 1e-9"/>')
    matched = f"""<mujoco model="AMC 2024 constrained linkage">
      <option gravity="0 0 {-P.g}"/>
      <worldbody><body name="moving_plane">{slides}
        <joint type="hinge" axis="0 0 1"/>{tiny}
        <body name="left_rope"><joint type="hinge" axis="0 -1 0"/>{tiny}
          <body name="payload" pos="0 0 {-P.l}">
            <joint type="hinge" axis="0 -1 0"/>{load}
            <site name="C1" size=".008"/><site name="C2" pos="{2*P.w} 0 0" size=".008"/>
          </body>
        </body>
      </body></worldbody>
    </mujoco>"""
    stiffness = 300000
    actuators = ''.join(
        f'<general tendon="rope{i}" biastype="affine" gainprm="0" '
        f'biasprm="{stiffness*P.l} {-stiffness} 0" forcelimited="true" forcerange="-120000 0"/>'
        for i in (1,2)
    )
    baseline = f"""<mujoco model="AMC 2024 lab-scale elastic baseline">
      <option integrator="implicitfast" gravity="0 0 {-P.g}" timestep="{NATIVE_STEP}"/>
      <worldbody>
        <geom type="plane" pos="0 0 -1" size="2 2 .03"/>
        <body>{slides}<inertial pos="0 0 0" mass="1e5" diaginertia="1 1 1"/>
          <site name="B1" size=".008"/></body>
        <body>{slides}<inertial pos="0 0 0" mass="1e5" diaginertia="1 1 1"/>
          <site name="B2" size=".008"/></body>
        <body name="payload"><freejoint/>
          <geom type="box" size="{P.w} .02 .018" mass="{P.m}"/>
          <site name="C1" pos="{-P.w} 0 {P.d}" size=".008"/>
          <site name="C2" pos="{P.w} 0 {P.d}" size=".008"/>
        </body>
      </worldbody>
      <tendon>
        <spatial name="rope1"><site site="B1"/><site site="C1"/></spatial>
        <spatial name="rope2"><site site="B2"/><site site="C2"/></spatial>
      </tendon>
      <actuator>{actuators}</actuator>
    </mujoco>"""
    for name, xml in (("matched.xml", matched), ("baseline.xml", baseline)):
        (OUT / name).write_text(xml, encoding="utf-8")
    return mj.MjModel.from_xml_string(matched), mj.MjModel.from_xml_string(baseline)


def load_measures(model, data, tips_xyz, center_accel, tensions=None):
    center = data.xipos[model.body("payload").id].copy()
    hooks = np.array([data.site(f"C{i}").xpos for i in (1,2)])
    xy = tips_xyz[1,:2]-tips_xyz[0,:2]
    h = xy/np.linalg.norm(xy)
    ropes = hooks-tips_xyz
    lengths = np.linalg.norm(ropes,axis=1)
    axis = hooks[1]-hooks[0]
    angles = np.r_[np.arctan2(ropes[:,:2]@h, -ropes[:,2]),
                   np.arctan2(axis[2], np.linalg.norm(axis[:2])),
                   np.arctan2(axis[1],axis[0])]
    directions = (-ropes/lengths[:,None]).T
    resultant = P.m*(center_accel+[0,0,P.g])
    if tensions is None:
        tensions = np.linalg.lstsq(directions,resultant,rcond=None)[0]
    reaction = np.linalg.norm(resultant-directions@tensions)
    return center, hooks, angles, tensions, lengths, reaction


def pack(q, length):
    a,b,c,d = q[:4]
    return [c, a, length, -d, b, length]


def output_row(t, q, v, a, torque, velocity, acceleration, measures, contacts, targets):
    center, hooks, angles, tension, length, reaction = measures
    angles6 = np.asarray(pack(q,P.l))+[-np.pi/2,0,0,np.pi/2,0,0]
    target6 = np.asarray(pack(targets,P.l))+[-np.pi/2,0,0,np.pi/2,0,0]
    offsets = target6 - [-np.pi/2, np.deg2rad(P.initial_pitch_deg), P.l,
                          np.pi/2, np.deg2rad(P.initial_pitch_deg), P.l]
    # Replay bypasses the GUI filter, so the applied target equals the command.
    return np.r_[t,angles6,pack(v,0),pack(a,0),torque,center,velocity,acceleration,
                 hooks.ravel(),angles,tension,length,contacts,offsets,offsets,reaction]


class ConstrainedEngine:
    def __init__(self, model):
        self.model = model
        self.data = mj.MjData(model)
        self.mass = np.empty((model.nv,model.nv))
        self.body_id = model.body("payload").id

    def acceleration(self, q, v, prescribed=None, torque=None):
        model, data = self.model, self.data
        native_q, jac, curvature = derivatives(linkage,q,v)
        data.qpos[:] = native_q
        data.qvel[:] = jac@v
        mj.mj_forward(model,data)
        mj.mj_fullM(model,data,self.mass)
        reduced_mass = jac.T@self.mass@jac
        reduced_mass[:4,:4] += np.eye(4)*(P.M*P.L**2/3)
        bias = jac.T@(self.mass@curvature+data.qfrc_bias)
        bias[:2] += .5*P.M*P.g*P.L*np.cos(q[:2])
        if prescribed is not None:
            alpha_acc = -(reduced_mass[4,:4]@prescribed+bias[4])/reduced_mass[4,4]
            acceleration = np.r_[prescribed,alpha_acc]
            torque = (reduced_mass@acceleration+bias)[:4]
        else:
            acceleration = np.linalg.solve(reduced_mass,np.r_[torque,0]-bias)
        return acceleration, torque, jac@acceleration+curvature

    def run(self, times, knots, alpha0, dt, torque_profile=None, initial_states=None):
        model, data = self.model, self.data
        q0 = knots[0]
        torque_mode = torque_profile is not None
        state = np.r_[q0,alpha0,np.zeros(5)] if torque_mode else np.array([alpha0,0.0])
        window_states = {} if initial_states is None else {
            round(row[0]/P.sample_dt_s):row[1:] for row in initial_states
        }

        def at(t, y):
            target, v, a = command(t,knots)
            if torque_mode:
                q, v = y[:5],y[5:]
                torque = np.array([np.interp(t,times,torque_profile[:,i]) for i in range(4)])
                acc, applied, native = self.acceleration(q,v,torque=torque)
                derivative = np.r_[v,acc]
            else:
                q,v = np.r_[target,y[0]],np.r_[v,y[1]]
                acc, applied, native = self.acceleration(q,v,prescribed=a)
                derivative = np.array([y[1],acc[4]])
            return derivative,q,v,acc,applied,native,target

        result = []
        substeps = round(P.sample_dt_s/dt)
        dt = P.sample_dt_s/substeps
        jac = np.empty((3,model.nv))
        jac_dot = np.empty_like(jac)
        for index,t in enumerate(times):
            if index in window_states:
                state = window_states[index].copy()
            first,q,v,a,torque,native_a,target = at(t,state)
            mj.mj_jacBodyCom(model,data,jac,None,self.body_id)
            mj.mj_jacDot(model,data,jac_dot,None,data.xipos[self.body_id],self.body_id)
            linear_v = jac@data.qvel
            linear_a = jac@native_a+jac_dot@data.qvel
            measure = load_measures(model,data,np.array(tips(q)),linear_a)
            result.append(output_row(t,q,v,a,torque,linear_v,linear_a,measure,data.ncon,target))
            if index == len(times)-1:
                break
            for sub in range(substeps):
                ts = t+sub*dt
                k1 = first if sub == 0 else at(ts,state)[0]
                k2 = at(ts+dt/2,state+dt*k1/2)[0]
                k3 = at(ts+dt/2,state+dt*k2/2)[0]
                k4 = at(ts+dt,state+dt*k3)[0]
                state = state + dt*(k1+2*k2+2*k3+k4)/6
        return np.array(result)


def run_baseline(model, times, knots, center0):
    d = mj.MjData(model)
    d.qpos[6:9] = center0
    d.qpos[9] = 1
    result = []
    for t in times:
        for sub in range(round(P.sample_dt_s/NATIVE_STEP)):
            ts = t+sub*NATIVE_STEP
            if ts > times[-1]+1e-12:
                break
            q,v,a = command(ts,knots)
            def tip_coordinates(angles):
                left,right = tips(angles)
                return np.column_stack((left,right))
            positions,jac,_ = derivatives(tip_coordinates,q,v)
            d.qpos[:6] = positions
            d.qvel[:6] = jac@v
            mj.mj_fwdPosition(model,d)
            model.actuator_biasprm[:,2] = -17000*np.clip((d.ten_length-P.l)/.001,0,1)
            if sub == 0:
                mj.mj_forward(model,d)
                measure = load_measures(model,d,positions.reshape(2,3),d.qacc[6:9],-d.actuator_force)
                result.append(output_row(t,q,v,a,[np.nan]*4,d.qvel[6:9],d.qacc[6:9],
                                         measure,d.ncon,q))
            if ts < times[-1]:
                mj.mj_step(model,d)
    if any(w.number for w in d.warning):
        raise RuntimeError("MuJoCo baseline generated a numerical warning")
    return np.array(result)


def save(path, names, values):
    np.savetxt(path,values,delimiter=",",header=",".join(names),comments="",fmt="%.12g")


def main():
    matched_model, base_model = make_models()
    engine = ConstrainedEngine(matched_model)
    manifest = {"mujoco":mj.__version__, "baseline_dt_s":NATIVE_STEP, "source_hashes":{}}
    files = [*ROOT.parent.glob("mujoco/dual_crane_case_*.xml"), ROOT.parent/"mujoco/view_dual_crane.py"]
    for path in files:
        manifest["source_hashes"][path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    for path in sorted(OUT.glob("*_matlab.csv")):
        case = path.name.removesuffix("_matlab.csv")
        with path.open(encoding="utf-8-sig") as file:
            names = next(csv.reader(file))
        reference = np.loadtxt(path,delimiter=",",skiprows=1)
        knots = np.loadtxt(OUT/f"{case}_knots.csv",delimiter=",")[:,1:]
        times = reference[:,0]
        alpha0 = reference[0,names.index("sway1")]
        torque = reference[:,19:23]
        center0 = reference[0,23:26]
        names += [f"{prefix}_{col}" for prefix in ("target_delta","applied_delta")
                  for col in ("theta1","phi1","l1","theta2","phi2","l2")]+["reaction_N"]
        baseline = run_baseline(base_model,times,knots,center0)
        save(OUT/f"{case}_baseline.csv",names,baseline)
        save(OUT/f"{case}_matched.csv",names,engine.run(times,knots,alpha0,P.sample_dt_s))
        save(OUT/f"{case}_fine.csv",names,engine.run(times,knots,alpha0,P.fine_dt_s))
        initials = np.loadtxt(OUT/f"{case}_torque_initials.csv",delimiter=",")
        save(OUT/f"{case}_torque.csv",names,engine.run(times,knots,alpha0,P.fine_dt_s,torque,initials))
        print(f"MuJoCo {case}: elastic baseline, fixed-length linkage, half step and torque replay",flush=True)
    (OUT/"manifest.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
    print(f"MuJoCo {mj.__version__} completed",flush=True)


if __name__ == "__main__":
    main()
