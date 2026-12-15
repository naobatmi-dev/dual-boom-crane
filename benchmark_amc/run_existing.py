"""Check the original viewer controls with both winches fixed."""

import sys

from run_mujoco import OUT, P, ROOT, command, np, save

sys.path.insert(0, str(ROOT.parent / "mujoco"))
from view_dual_crane import CraneModel


def main():
    knots = np.loadtxt(OUT/f"seed_{P.independent_seeds[0]}_knots.csv",delimiter=",")[:,1:]
    for path in sorted((ROOT.parent/"mujoco").glob("dual_crane_case_*.xml")):
        crane = CraneModel(path)
        m,d = crane.model,crane.data
        joints = [m.joint(name).id for name in ("c1_slew","c1_luff","c2_slew","c2_luff")]
        qp = m.jnt_qposadr[joints]
        qv = m.jnt_dofadr[joints]
        angles = [0,1,3,4]
        cables = list(crane.cables)
        initial = d.qpos[qp].copy()
        rows = []
        for step in range(round(6/m.opt.timestep)+1):
            t = step*m.opt.timestep
            q,_,_ = command(t,knots)
            delta = (q-knots[0])[[2,0,3,1]] * [1,1,-1,1]
            d.ctrl[angles] = np.rad2deg(delta)
            if step % 5 == 0:
                crane.forward()
                rows.append(np.r_[t,d.ctrl,crane.applied_ctrl,np.rad2deg(d.qpos[qp]-initial),
                                  np.rad2deg(d.qvel[qv]),np.rad2deg(d.qacc[qv]),
                                  [crane.paid_length(i) for i in cables],
                                  d.actuator_length[cables],-d.actuator_force[cables],d.ncon])
            crane.step()
        data = np.array(rows)
        assert np.isfinite(data).all() and not any(w.number for w in d.warning)
        assert np.all(data[:,[3,6,9,12]] == 0)
        channels = ("theta1","phi1","l1","theta2","phi2","l2")
        joint_channels = ("theta1","phi1","theta2","phi2")
        names = (["t"]+[f"{prefix}_{name}" for prefix in ("target","applied") for name in channels]
                 +[f"{prefix}_{name}" for prefix in ("actual_deg","rate_deg_s","accel_deg_s2")
                   for name in joint_channels]
                 +["paid1","paid2","distance1","distance2","T1","T2","contacts"])
        save(OUT/f"{path.stem}_original.csv",names,data)
        crane.close()
        print("Original viewer",path.stem,"loaded and stepped with both winches fixed")


if __name__ == "__main__":
    main()
