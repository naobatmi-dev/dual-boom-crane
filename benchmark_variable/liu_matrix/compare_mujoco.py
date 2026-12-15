"""Compare the seven-coordinate MATLAB model with a MuJoCo constrained linkage."""
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "output"
sys.path.insert(0, str(ROOT.parents[1]))
from benchmark_amc.run_mujoco import derivatives, mj
from benchmark_variable.comparison_plot import plot_comparison


COORDINATES = ("theta1", "theta2", "phi1", "phi2", "alpha1", "l1", "l2")
DEPENDENT = ("alpha2", "alpha3", "chi")
POSITION = ("px", "py", "pz")
DRIVEN = [0, 1, 2, 3, 5, 6]
STEPS = (.001, .0005)
MAX_ERROR = {
    "rad": 1e-4, "rad/s": 1e-3, "rad/s²": 1e-2,
    "m": 5e-5, "m/s": 1e-3, "m/s²": 1e-2, "N": 1e-2,
}


def save_csv(path, names, values):
    np.savetxt(path, values, delimiter=",", header=",".join(names),
               comments="", fmt="%.16g", encoding="utf-8")


def high_order_derivatives(mapping, q, v):
    """Five-point centered differences for the closure Jacobian and curvature."""
    step = 0.0003
    dt = 0.01/max(1.0, np.linalg.norm(v))
    offsets = np.vstack((step*np.eye(len(q)), dt*v))
    samples = mapping(np.vstack((q, q+offsets, q-offsets, q+2*offsets, q-2*offsets)))
    center = samples[0]
    plus, minus, plus2, minus2 = np.split(samples[1:], 4)
    jac = (8*(plus-minus)-(plus2-minus2))[:-1].T/(12*step)
    curvature = (16*((plus[-1]-center)+(minus[-1]-center))
                 - (plus2[-1]-center) - (minus2[-1]-center))/(12*dt**2)
    return center, jac, curvature


class ConstrainedCrane:
    def __init__(self, case, differentiate=derivatives, scale=1.0):
        self.differentiate = differentiate
        self.case = case
        self.p = p = SimpleNamespace(**case["parameters"])
        tiny = '<inertial pos="0 0 0" mass="1e-9" diaginertia="1e-10 1e-10 1e-10"/>'
        slides = "".join(f'<joint type="slide" axis="{a}"/>' for a in ("1 0 0", "0 1 0", "0 0 1"))
        xml = f"""<mujoco model="Two ideal variable-length cables">
        <option gravity="0 0 {-p.g}"/>
        <worldbody><body name="moving_plane">{slides}
          <joint type="hinge" axis="0 0 1"/>{tiny}
          <body name="rope">{tiny}<joint type="hinge" axis="0 -1 0"/>
            <body name="payout">{tiny}<joint type="slide" axis="0 0 -1"/>
              <body name="beam"><joint type="hinge" axis="0 -1 0"/>
                <inertial pos="{p.w} 0 {-p.d}" mass="{p.payloadMass}" diaginertia="1e-10 1e-10 1e-10"/>
                <site name="B1" size=".005"/><site name="B2" pos="{2*p.w} 0 0" size=".005"/>
              </body>
            </body>
          </body>
        </body></worldbody></mujoco>"""
        if scale == 1.0:
            (OUT / "winch_linkage.xml").write_text(xml, encoding="utf-8")
        else:
            xml = xml.replace("1e-9", str(1e-9*scale)).replace("1e-10", str(1e-10*scale))
        self.model = mj.MjModel.from_xml_string(xml)
        self.data = mj.MjData(self.model)
        self.body_id = self.model.body("beam").id
        self.mass = np.empty((self.model.nv, self.model.nv))
        self.jac = np.empty((3, self.model.nv))
        self.jac_dot = np.empty_like(self.jac)
        j = p.boomMass*p.L**2/3
        self.drums = np.array(p.drumMass).reshape(2)
        self.actuator_inertia = np.diag([j, j, j, j, 0, *self.drums])
        self.hold = np.array(case["hold"])
        self.amplitude = np.array(case["amplitude"])

    def tips(self, q):
        t1, t2, f1, f2 = q[..., :4].T
        p = self.p
        left = p.L*np.stack((np.cos(t1)*np.cos(f1), np.cos(t1)*np.sin(f1), np.sin(t1)), axis=-1)
        right = p.L*np.stack((-np.cos(t2)*np.cos(f2), np.cos(t2)*np.sin(f2), np.sin(t2)), axis=-1)
        return left, right + [p.s, 0, 0]

    def configuration(self, q):
        """Closure via the triangle B1–A2–B2, with both spans variable."""
        p = self.p
        left, right = self.tips(q)
        x, y, z = (right-left).T
        span = np.hypot(x, y)
        angle, l1, l2 = q[:, 4:7].T
        dx, dz = span-l1*np.sin(angle), z+l1*np.cos(angle)
        separation = np.hypot(dx, dz)
        if np.any(span <= 0) or np.any(separation <= 0):
            raise ValueError("Suspension plane or hook triangle is singular")
        beam = 2*p.w
        projection = (beam**2-l2**2+separation**2)/(2*separation)
        height_sq = beam**2-projection**2
        if np.any(height_sq <= 0):
            raise ValueError("Hook triangle is infeasible or singular")
        height = p.branch*np.sqrt(height_sq)
        hook_x = (projection*dx+height*dz)/separation
        hook_z = (projection*dz-height*dx)/separation
        beta = np.arctan2(hook_z, hook_x)
        yaw = np.arctan2(y, x)
        alpha2 = np.arctan2(hook_x-dx, dz-hook_z)
        return np.column_stack((left, yaw, angle, l1, beta-angle,
                                alpha2, beta+np.pi/2, np.arctan2(x, y)))

    def evaluate(self, t, state, measure=False):
        q, v = np.split(state, 2)
        p, model, data = self.p, self.model, self.data
        native, jac, curvature = self.differentiate(self.configuration, q, v)
        n = model.nv
        native_jac = jac[:n]
        data.qpos[:] = native[:n]
        data.qvel[:] = native_jac@v
        mj.mj_forward(model, data)
        mj.mj_fullM(model, data, self.mass)
        reduced_mass = native_jac.T@self.mass@native_jac + self.actuator_inertia
        bias = native_jac.T@(self.mass@curvature[:n]+data.qfrc_bias)
        bias[:2] += .5*p.boomMass*p.g*p.L*np.cos(q[:2])
        effort = self.hold + self.amplitude*np.sin(np.pi*t/self.case["duration"])
        applied = np.zeros(7)
        applied[DRIVEN] = effort
        a = np.linalg.solve(reduced_mass, applied-bias)
        if not measure:
            return np.r_[v,a]
        acceleration = jac@a+curvature
        center = data.xipos[self.body_id]
        mj.mj_jacBodyCom(model, data, self.jac, None, self.body_id)
        mj.mj_jacDot(model, data, self.jac_dot, None, center, self.body_id)
        span = np.linalg.norm(np.array([data.site(name).xpos for name in ("B1", "B2")])
                              - np.array(self.tips(q)), axis=1)
        tension = self.drums*a[5:]-effort[4:]
        return np.r_[t,q,v,a,effort,tension,center,self.jac@data.qvel,
                     self.jac@acceleration[:n]+self.jac_dot@data.qvel,
                     native[n:],jac[n:]@v,acceleration[n:],span,data.ncon]

    def run(self, step):
        state = np.array(self.case["initial"])
        sample = self.case["sampling"]
        steps = round(self.case["duration"]/step)
        stride = round(sample/step)
        rows = [self.evaluate(0, state, measure=True)]
        for i in range(steps):
            t = i*step
            k1 = self.evaluate(t, state)
            k2 = self.evaluate(t+step/2, state+step*k1/2)
            k3 = self.evaluate(t+step/2, state+step*k2/2)
            k4 = self.evaluate(t+step, state+step*k3)
            state += step*(k1+2*k2+2*k3+k4)/6
            if (i+1) % stride == 0:
                rows.append(self.evaluate((i+1)*step, state, measure=True))
        if any(w.number for w in self.data.warning):
            raise RuntimeError("MuJoCo generated a numerical warning")
        return np.array(rows)


def main():
    case = json.loads((OUT/"winch_comparison_input.json").read_text(encoding="utf-8-sig"))
    ref = np.genfromtxt(OUT/"variable_trajectory.csv", delimiter=",", names=True, encoding="utf-8-sig")
    engine = ConstrainedCrane(case)
    cols = ("t",*COORDINATES,*(f"v_{q}" for q in COORDINATES),*(f"a_{q}" for q in COORDINATES),
            *(f"u_{COORDINATES[i]}" for i in DRIVEN),"T1","T2",*POSITION,
            *(f"v_{q}" for q in POSITION),*(f"a_{q}" for q in POSITION),
            *DEPENDENT,*(f"v_{q}" for q in DEPENDENT),*(f"a_{q}" for q in DEPENDENT),"r1","r2","contacts")
    stats = ["step_s,field,unit,rmse,max_abs,t_at_max_s,limit,passed"]
    for step in STEPS:
        data = engine.run(step)
        sim = dict(zip(cols,data.T))
        np.testing.assert_allclose(ref["t"],sim["t"],rtol=0,atol=1e-12)
        for i in (1,2):
            np.testing.assert_allclose(sim[f"r{i}"],sim[f"l{i}"],rtol=0,atol=1e-12)
        assert min(sim["T1"].min(),sim["T2"].min()) > 0 and not np.any(sim["contacts"])
        assert all(np.max(np.abs(ref[f"u_{COORDINATES[i]}"]-sim[f"u_{COORDINATES[i]}"])) < 1e-12 for i in DRIVEN)
        save_csv(OUT/f"winch_mujoco_{step*1e6:.0f}us.csv",cols,data)
        for names,units in ((COORDINATES[:5]+DEPENDENT,("rad","rad/s","rad/s²")),
                            (COORDINATES[5:]+POSITION,("m","m/s","m/s²")),
                            (("T1","T2"),("N",))):
            for prefix,unit in zip(("","v_","a_"),units):
                for name in names:
                    field = prefix+name
                    diff = sim[field]-ref[field]
                    rms = np.sqrt(np.mean(diff**2))
                    i_max = np.argmax(np.abs(diff))
                    peak = abs(diff[i_max])
                    limit = MAX_ERROR[unit]
                    stats.append(f"{step},{field},{unit},{rms:.12g},{peak:.12g},{ref['t'][i_max]:.6g},"
                                 f"{limit},{rms<=limit/2 and peak<=limit}")
        print(f"MuJoCo {mj.__version__}, constrained RK4 {step*1000:g} ms: {len(data)} samples, "
              f"minimum tension {min(sim['T1'].min(),sim['T2'].min()):.6f} N",flush=True)
    (OUT/"winch_comparison_metrics.csv").write_text("\n".join(stats)+"\n",encoding="utf-8")
    plot_comparison(ref["t"],ref,sim,[
        (("l1","l2"), (r"$\ell_1$",r"$\ell_2$"), "Chiều dài (m)"),
        (POSITION, (r"$X$",r"$Y$",r"$Z$"), "Độ dời tâm dầm (m)"),
        (("a_px","a_py","a_pz"), (r"$X$",r"$Y$",r"$Z$"), "Gia tốc tâm dầm (m/s²)"),
        (("T1","T2"), (r"$T_1$",r"$T_2$"), "Lực căng (N)"),
    ],OUT/"winch_matlab_vs_mujoco.pdf",offset_fields=POSITION)
    plot_comparison(ref["t"],ref,sim,[
        (("alpha1","alpha2","alpha3"), (r"$\alpha_1$",r"$\alpha_2$",r"$\alpha_3$"), "Độ đổi góc từ lúc đầu (rad)"),
        (("v_px","v_py","v_pz"), (r"$X$",r"$Y$",r"$Z$"), "Vận tốc tâm dầm (m/s)"),
    ],OUT/"winch_angles_velocity.pdf",offset_fields=("alpha1","alpha2","alpha3"))


if __name__ == "__main__":
    main()
