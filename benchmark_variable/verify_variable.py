"""Numerical verification, sample-by-sample traces and overlay plots."""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from comparison_plot import plot_comparison
from variable_mujoco import FIELDS, OUT, P, ROOT


ANG = ("theta1","phi1","theta2","phi2")
POS = ("px","py","pz")
ROT = ("wx","wy","wz")
L = ("l1","l2")
EFFORT = tuple(f"u_{c}" for c in (*ANG,*L))
GROUPS = {
    "boom_angle": (ANG,"rad","Góc cần"),
    "boom_rate": (tuple(f"v_{c}" for c in ANG),"rad/s","Vận tốc góc cần"),
    "boom_accel": (tuple(f"a_{c}" for c in ANG),"rad/s²","Gia tốc góc cần"),
    "load_pos": (POS,"m","Vị trí tải"),
    "load_vel": (tuple(f"v_{c}" for c in POS),"m/s","Vận tốc tải"),
    "load_acc": (tuple(f"a_{c}" for c in POS),"m/s²","Gia tốc tải"),
    "load_pose": (("qw","qx","qy","qz"),"rad","Sai góc tư thế tải"),
    "load_omega": (tuple(f"v_{c}" for c in ROT),"rad/s","Vận tốc góc tải"),
    "load_alpha": (tuple(f"a_{c}" for c in ROT),"rad/s²","Gia tốc góc tải"),
    "length": (L,"m","Chiều dài nhả"),
    "length_rate": (("v_l1","v_l2"),"m/s","Tốc độ tời"),
    "length_acc": (("a_l1","a_l2"),"m/s²","Gia tốc tời"),
    "span": (("r1","r2"),"m","Khoảng cách hai đầu"),
    "span_rate": (("vr1","vr2"),"m/s","Tốc độ đổi khoảng cách"),
    "span_acc": (("ar1","ar2"),"m/s²","Gia tốc đổi khoảng cách"),
    "tension": (("T1","T2"),"N","Lực căng"),
    "effort": (EFFORT,"N·m / N","Mô-men cần và lực tời"),
}


def read(name, mode):
    path=OUT/f"{name}_{mode}.csv"
    with path.open(encoding="utf-8-sig") as f:
        headers=f.readline().startswith("time,")
    data = np.loadtxt(path,delimiter=",",skiprows=int(headers),encoding="utf-8-sig")
    assert data.shape[1] == len(FIELDS) and np.isfinite(data).all()
    return dict(zip(FIELDS,data.T))


def column(data, keys):
    return np.column_stack([data[key] for key in keys])


def difference(a,b,group,fields):
    qa,qb = column(a,fields),column(b,fields)
    if group == "load_pose":
        signs = np.where(np.sum(qa*qb,axis=1)<0,-1.,1.)[:,None]
        qa = qa/np.linalg.norm(qa,axis=1)[:,None]
        qb = signs*qb/np.linalg.norm(qb,axis=1)[:,None]
        return 4*np.arctan2(np.linalg.norm(qa-qb,axis=1),np.linalg.norm(qa+qb,axis=1))[:,None]
    return qb-qa


def csv_file(path, columns, rows):
    with path.open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.writer(f)
        w.writerow(columns)
        w.writerows(rows)


def events(t,T):
    active = T > 1e-7
    intervals = np.flatnonzero(np.diff(np.r_[False,~active,False])).reshape(-1,2)
    catches = t[np.flatnonzero(~active[:-1] & active[1:])+1]
    return "|".join(f"{t[i]:.3f}-{t[j-1]:.3f}" for i,j in intervals), catches


def energy_error(data):
    power = data["power"]
    work = np.r_[0,np.cumsum(np.diff(data["time"])*(power[:-1]+power[1:])/2)]
    return float(np.max(np.abs(data["energy"]-data["energy"][0]-work)))


def physical_checks(name,data,level):
    t = data["time"]
    T = column(data,("T1","T2"))
    ell = column(data,L)
    r = column(data,("r1","r2"))
    stretch = r-ell
    pull_while_slack = max(float(np.max(T[stretch < -1e-8],initial=0)),0)
    momentum = np.zeros((len(t),3))
    for i in (1,2):
        direction = column(data,[f"A{i}{a}" for a in "xyz"])-column(data,[f"B{i}{a}" for a in "xyz"])
        momentum += direction/r[:,i-1,None]*T[:,i-1,None]
    balance = float(np.max(np.abs(P["mass"]*(column(data,("a_px","a_py","a_pz"))+
                                             [0,0,P["g"]])-momentum)))
    err_energy = energy_error(data)
    free = (T <= 1e-7).all(axis=1)
    freefall = float(np.max(np.abs(data["a_pz"][free]+P["g"]),initial=0))
    ev1, catch1 = events(t,T[:,0])
    ev2, catch2 = events(t,T[:,1])
    if name=="static":
        assert np.max(np.abs(column(data,("a_px","a_py","a_pz","a_l1","a_l2")))) < 1e-6
    if name=="sync_reel":
        assert np.ptp(ell[:,0]) > .04 and np.max(np.abs(ell[:,0]-ell[:,1])) < 1e-7
    if name=="one_slack":
        assert T[0,0] == 0 and T[0,1] > 0 and len(catch1)
    if name=="both_slack":
        assert free[0] and len(catch1) and len(catch2) and freefall < 1e-6
    assert T.min() >= -1e-10 and ell.min() > 0 and pull_while_slack <= 1e-8 and balance < 1e-6
    return [name,level,float(ell.min()),float(ell.max()),float(T.min()),float(T.max()),
            ev1,ev2,catch1[0] if len(catch1) else "",catch2[0] if len(catch2) else "",
            freefall,balance,err_energy]


def plot_case(name,a,b):
    panels = ((L,"Chiều dài nhả l (m)"),(("r1","r2"),"Khoảng cách hai đầu r (m)"),
              (("T1","T2"),"Lực căng T (N)"),(POS,"Tâm tải (m)"),
              (("a_px","a_py","a_pz"),"Gia tốc tải (m/s²)"),(ANG,"Góc cần (rad)"))
    fig,axes=plt.subplots(3,2,figsize=(11,7.5),layout="constrained")
    t=a["time"]
    for ax,(fields,title) in zip(axes.ravel(),panels):
        for i,key in enumerate(fields):
            color=("#24638d","#c26e35","#2a847a","#865598")[i]
            ax.plot(t,a[key],color=color,lw=1.55,label=key)
            ax.plot(t,b[key],color=color,ls="--",lw=.95,alpha=.95)
        ax.set_title(title,loc="left")
        ax.set_xlabel("Thời gian (s)")
        ax.legend(loc="best",frameon=False,ncols=len(fields),fontsize=7)
        ax.grid(alpha=.2)
    fig.suptitle(f"{name}  ·  MATLAB liền  ·  MuJoCo gạch",fontsize=13)
    fig.savefig(OUT/"plots"/f"{name}.png",dpi=145)
    plt.close(fig)


def main():
    (OUT/"plots").mkdir(exist_ok=True)
    tests = json.loads((OUT/"inputs.json").read_text())["cases"]
    metrics,physical = [],[]
    for test in tests:
        name = test["name"]
        a = read(name,"matlab")
        models = [read(name,f"mj{i}") for i in range(len(P["mj_dt"]))]
        for b in models:
            np.testing.assert_allclose(a["time"],b["time"],atol=1e-9,rtol=0)
        physical.append(physical_checks(name,a,"MATLAB"))
        physical.append(physical_checks(name,models[-1],"MuJoCo fine"))
        for label,truth,actual in [
            *[(f"mj{i}",a,b) for i,b in enumerate(models)],
            ("step_0_1",models[0],models[1]),("step_1_2",models[1],models[2]),
        ]:
            for group,(fields,unit,_) in GROUPS.items():
                diff = difference(truth,actual,group,fields)
                limit = P["max_error"][group]
                for j,key in enumerate(fields if group != "load_pose" else ("quaternion_distance",)):
                    rms = float(np.sqrt(np.mean(diff[:,j]**2)))
                    peak = float(np.max(np.abs(diff[:,j])))
                    effort_unit = "N" if key in ("u_l1","u_l2") else "N·m"
                    metrics.append([name,test["group"],label,group,key,effort_unit if group=="effort" else unit,rms,peak,
                                    limit/2,limit,rms <= limit/2 and peak <= limit])
        for i in (1,2):
            _,ma=events(a["time"],a[f"T{i}"])
            _,mj=events(models[-1]["time"],models[-1][f"T{i}"])
            assert len(ma)==len(mj) and np.max(np.abs(ma-mj),initial=0)<.00501, (name,i,ma,mj)
        plot_case(name,a,models[-1])
        if name == "seed_1981":
            plot_comparison(a["time"], a, models[-1], [
                (L, (r"$\ell_1$",r"$\ell_2$"), "Chiều dài nhả (m)"),
                (POS, (r"$X$",r"$Y$",r"$Z$"), "Độ dời tâm tải (m)"),
                (("a_px","a_py","a_pz"), (r"$X$",r"$Y$",r"$Z$"), "Gia tốc tâm tải (m/s²)"),
                (("T1","T2"), (r"$T_1$",r"$T_2$"), "Lực căng (N)"),
            ], OUT/"plots"/"seed_1981_direct.pdf", offset_fields=POS)
        elif name == "both_slack":
            plot_comparison(a["time"], a, models[-1], [
                (("pz",), (r"$Z$",), "Độ dời tâm tải (m)"),
                (("a_pz",), (r"$Z$",), "Gia tốc tâm tải (m/s²)"),
                (("T1","T2"), (r"$T_1$",r"$T_2$"), "Lực căng (N)"),
            ], OUT/"plots"/"both_slack_direct.pdf", offset_fields=("pz",))
    csv_file(OUT/"metrics.csv",["case","set","mode","group","field","unit","rmse","max_abs",
                               "rmse_limit","max_limit","passed"],metrics)
    csv_file(OUT/"physical.csv",["case","solver","min_length","max_length","min_T","max_T",
                                "slack_l1_s","slack_l2_s","first_catch1_s","first_catch2_s",
                                "freefall_error_m_s2","force_residual_N","energy_residual_J"],physical)
    print(f"Verification: {len(tests)} cases, {len(metrics)} metric rows")


if __name__ == "__main__":
    main()
