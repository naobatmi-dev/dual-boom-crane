"""Generate shared inputs and simulate the variable-length cranes in MuJoCo."""

import argparse
import json
import math
import os
from pathlib import Path
import sys

runtime = Path(os.getenv("LOCALAPPDATA", "")) / "MuJoCo" / "dualcrane-runtime"
if runtime.is_dir():
    sys.path.insert(0, str(runtime))

import mujoco as mj
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "output"
P = json.loads((ROOT / "config.json").read_text())
DRIVEN_Q = [0, 1, 2, 3, 11, 12]
DRIVEN_V = [0, 1, 2, 3, 10, 11]


def prepare():
    OUT.mkdir(exist_ok=True)
    phi = math.radians(P["pitch_deg"])
    dx = P["w"] - P["s"]/2 + P["L"]*math.cos(phi)
    low = P["l0"]
    high = low + 0.1
    for _ in range(50):
        r = (low + high)/2
        vertical = math.sqrt(r*r-dx*dx)
        if P["k"]*(r-P["l0"])*vertical/r > P["mass"]*P["g"]/2:
            high = r
        else:
            low = r
    r = (low + high)/2
    vertical = math.sqrt(r*r-dx*dx)
    strength = P["k"]*(r-P["l0"])
    z = P["L"]*math.sin(phi) - P["d"] - vertical
    pitch_gravity = P["M"]*P["g"]*P["L"]*math.cos(phi)/2
    pitch_load = P["L"]*strength*(-math.sin(phi)*dx+math.cos(phi)*vertical)/r
    initial = [-np.pi/2,phi,np.pi/2,phi,P["s"]/2,0,z,1,0,0,0,P["l0"],P["l0"],*([0]*12)]
    hold_effort = [0,pitch_gravity+pitch_load,0,pitch_gravity+pitch_load,-strength,-strength]
    zeros = [0]*6
    cases = []

    def add(name, knots, initial_lengths=(0,0), duration=P["duration"], open_loop=False,
            group="diagnostic", seed=None):
        cases.append(dict(name=name,knots=knots,initial_lengths=initial_lengths,duration=duration,
                          open_loop=open_loop,group=group,seed=seed))

    add("static", [zeros]*4)
    add("sync_reel", [zeros,[0,0,0,0,-.055,-.055],[0,0,0,0,.045,.045],zeros])
    add("differential", [zeros,[0,0,0,0,-.04,.055],[0,0,0,0,.04,-.045],zeros])
    add("mixed", [zeros,[.08,.06,-.03,-.04,-.04,.03],[-.05,.025,.07,.02,.04,-.05],zeros])
    add("one_slack", [zeros,[0,0,0,0,-.055,-.015],zeros,zeros], initial_lengths=(.025,0))
    add("both_slack", [zeros,[0,0,0,0,-.04,-.04],zeros,zeros], initial_lengths=(.028,.028))
    add("same_effort", [zeros,[.002,.003,-.002,-.001,.06,-.045],zeros,zeros],
        duration=.9,open_loop=True)
    for seed in P["holdout_seeds"]:
        rng = np.random.default_rng(seed)
        random_knots = (rng.uniform(-1,1,(2,6))*[.07,.07,.07,.07,.04,.04]).tolist()
        add(f"seed_{seed}",[zeros,*random_knots,zeros],group="holdout",seed=seed)
    data = dict(initial=initial,hold_effort=hold_effort,cases=cases,columns=FIELDS)
    (OUT/"inputs.json").write_text(json.dumps(data,indent=2),encoding="utf-8")
    return data


def reference(t, knots, initial, duration):
    dt = duration/(len(knots)-1)
    i = min(len(knots)-2, max(0,int(t/dt)))
    s = min(1,max(0,t/dt-i))
    delta = knots[i+1]-knots[i]
    return (initial+knots[i]+s**3*(10+s*(-15+6*s))*delta,
            30*s*s*(1-s)**2/dt*delta,
            60*s*(1-s)*(1-2*s)/dt**2*delta)


def build_xml():
    trans = P["M"]*P["L"]**2/12
    body = []
    motors = []
    ropes = []
    for number in (1,2):
        body.append(f"""
      <body name="turntable{number}" pos="{(number-1)*P['s']} 0 0">
        <joint name="theta{number}" type="hinge" axis="0 0 1" damping="{P['boom_damping']}"/>
        <inertial pos="0 0 0" mass=".08" diaginertia="{P['hub_inertia']} {P['hub_inertia']} {P['hub_inertia']}"/>
        <geom type="cylinder" size=".07 .025" mass="0" contype="0" conaffinity="0"/>
        <body name="boom{number}">
          <joint name="phi{number}" type="hinge" axis="1 0 0" damping="{P['boom_damping']}"/>
          <inertial pos="0 {P['L']/2} 0" mass="{P['M']}"
                    diaginertia="{trans} {P['boom_axial_inertia']} {trans}"/>
          <geom type="capsule" fromto="0 0 0 0 {P['L']} 0" size=".014" rgba=".27 .57 .76 1"
                mass="0" contype="0" conaffinity="0"/>
          <site name="A{number}" pos="0 {P['L']} 0" size=".007"/>
        </body>
      </body>""")
        motors.extend([f'<motor joint="theta{number}"/>',f'<motor joint="phi{number}"/>'])
        ropes.append(f'<spatial name="rope{number}" width=".004"><site site="A{number}"/><site site="B{number}"/></spatial>')
    winches = []
    for number in (1,2):
        winches.append(f"""
      <body name="winch{number}" pos="0 {1+number} 0">
        <joint name="l{number}" type="slide" axis="1 0 0" damping="{P['winch_damping']}"/>
        <inertial pos="0 0 0" mass="{P['winch_mass']}" diaginertia=".001 .001 .001"/>
      </body>""")
    inertia = " ".join(str(value) for value in P["load_inertia"])
    return f"""<mujoco model="Dual Boom Crane - variable length">
  <option timestep="{P['mj_dt'][0]}" integrator="RK4" gravity="0 0 {-P['g']}">
    <flag energy="enable"/>
  </option>
  <worldbody>
    {''.join(body)}
    <body name="payload"><freejoint/>
      <inertial pos="0 0 0" mass="{P['mass']}" diaginertia="{inertia}"/>
      <geom type="box" size="{P['w']} .03 .025" mass="0" contype="0" conaffinity="0" rgba=".68 .55 .28 1"/>
      <site name="B1" pos="{-P['w']} 0 {P['d']}" size=".009"/>
      <site name="B2" pos="{P['w']} 0 {P['d']}" size=".009"/>
    </body>
    {''.join(winches)}
  </worldbody>
  <tendon>{''.join(ropes)}</tendon>
  <actuator>{''.join(motors)}
    <motor joint="l1"/><motor joint="l2"/><motor tendon="rope1"/><motor tendon="rope2"/>
  </actuator>
</mujoco>
"""


FIELDS = (["time","theta1","phi1","theta2","phi2","px","py","pz","qw","qx","qy","qz","l1","l2"]
          + [f"v_{name}" for name in ("theta1","phi1","theta2","phi2","px","py","pz","wx","wy","wz","l1","l2")]
          + [f"a_{name}" for name in ("theta1","phi1","theta2","phi2","px","py","pz","wx","wy","wz","l1","l2")]
          + ["T1","T2","r1","r2","vr1","vr2","ar1","ar2"]
          + ["u_theta1","u_phi1","u_theta2","u_phi2","u_l1","u_l2","energy","power"]
          + [f"{prefix}_{variable}" for prefix in ("ref","v_ref","a_ref")
             for variable in ("theta1","phi1","theta2","phi2","l1","l2")]
          + [f"{site}{i}{axis}" for site in "AB" for i in (1,2) for axis in "xyz"])


class Simulator:
    def __init__(self, xml, suite, test, timestep):
        self.m = mj.MjModel.from_xml_string(xml)
        self.m.opt.timestep = timestep
        self.d = mj.MjData(self.m)
        initial = np.array(suite["initial"])
        initial[11:13] += test["initial_lengths"]
        self.d.qpos[:] = initial[:13]
        self.d.qvel[:] = initial[13:]
        self.initial = initial[DRIVEN_Q]
        self.hold = np.array(suite["hold_effort"])
        self.knots = np.array(test["knots"])
        self.test = test
        self.kp = np.array([P["kp_angle"]]*4+[P["kp_winch"]]*2)
        self.kd = np.array([P["kd_angle"]]*4+[P["kd_winch"]]*2)
        self.effort = self.hold.copy()

    def control(self, _m, d):
        target,rate,_ = reference(d.time,self.knots,self.initial,self.test["duration"])
        self.effort = (self.hold+target-self.initial if self.test["open_loop"] else
                       self.hold+self.kp*(target-d.qpos[DRIVEN_Q])+self.kd*(rate-d.qvel[DRIVEN_V]))
        stretch = d.ten_length-d.qpos[11:13]
        stretch_rate = d.ten_velocity-d.qvel[10:12]
        tension = np.maximum(0,P["k"]*np.maximum(0,stretch)+
                             P["c"]*np.clip(stretch/P["epsilon"],0,1)*stretch_rate)
        d.ctrl[:6] = self.effort
        d.ctrl[4:6] += tension
        d.ctrl[6:8] = -tension

    def row(self):
        m,d = self.m,self.d
        mj.mj_forward(m,d)
        targets = reference(d.time,self.knots,self.initial,self.test["duration"])
        world_pos = {}
        world_v = {}
        world_a = {}
        jac = np.empty((3,m.nv))
        jacdot = np.empty_like(jac)
        for name in ("A1","A2","B1","B2"):
            site = d.site(name)
            world_pos[name] = site.xpos.copy()
            mj.mj_jacSite(m,d,jac,None,site.id)
            body = m.site_bodyid[site.id]
            mj.mj_jacDot(m,d,jacdot,None,site.xpos,body)
            world_v[name] = jac@d.qvel
            world_a[name] = jac@d.qacc+jacdot@d.qvel
        spanacc = []
        for i in (1,2):
            a,b = f"A{i}",f"B{i}"
            span = d.ten_length[i-1]
            direction = (world_pos[a]-world_pos[b])/span
            relative_v = world_v[a]-world_v[b]
            spanacc.append(direction@(world_a[a]-world_a[b])+
                           (relative_v@relative_v-d.ten_velocity[i-1]**2)/span)
        tension = -d.actuator_force[6:8]
        stretch = np.maximum(d.ten_length-d.qpos[11:13],0)
        energy = d.energy.sum()+.5*P["k"]*(stretch@stretch)
        power = (self.effort@d.qvel[DRIVEN_V]-P["boom_damping"]*np.sum(d.qvel[:4]**2)
                 -P["winch_damping"]*np.sum(d.qvel[10:12]**2)
                 +(P["k"]*stretch-tension)@(d.ten_velocity-d.qvel[10:12]))
        return np.r_[d.time,d.qpos,d.qvel,d.qacc,tension,d.ten_length,d.ten_velocity,spanacc,
                     self.effort,energy,power,*targets,*world_pos.values()]

    def run(self, sample_dt=P["sample_dt"]):
        mj.set_mjcb_control(self.control)
        try:
            steps = round(self.test["duration"]/self.m.opt.timestep)
            substeps = round(sample_dt/self.m.opt.timestep)
            rows = []
            for i in range(steps+1):
                if i % substeps == 0:
                    rows.append(self.row())
                if i < steps:
                    mj.mj_step(self.m,self.d)
            data = np.array(rows)
            if any(w.number for w in self.d.warning) or not np.isfinite(data).all():
                raise RuntimeError(f'MuJoCo numerical failure in {self.test["name"]}')
            return data
        finally:
            mj.set_mjcb_control(None)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare",action="store_true")
    args = parser.parse_args()
    if args.prepare:
        prepare()
        return
    suite = json.loads((OUT/"inputs.json").read_text())
    xml = build_xml()
    (OUT/"variable_crane.xml").write_text(xml,encoding="utf-8")
    for test in suite["cases"]:
        for index, dt in enumerate(P["mj_dt"]):
            values = Simulator(xml,suite,test,dt).run()
            np.savetxt(OUT/f'{test["name"]}_mj{index}.csv',values,delimiter=",",
                       header=",".join(FIELDS),comments="",fmt="%.13g")
        print(f'MuJoCo {test["name"]}: {len(P["mj_dt"])} timesteps',flush=True)
    print(f"MuJoCo {mj.__version__}",flush=True)


if __name__ == "__main__":
    main()
