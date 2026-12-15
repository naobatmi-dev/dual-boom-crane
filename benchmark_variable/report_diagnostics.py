"""Regenerate report figures from the fixed-cable traces and winch refinement."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent
AMC = ROOT.parent / "benchmark_amc" / "output"
TEX = ROOT / "latex"
OUT = ROOT / "liu_matrix" / "output"
BLUE, ORANGE, GREEN = "#114e80", "#b64a18", "#00816b"
ANGLES = ("alpha1", "alpha2", "alpha3", "alpha4")
MODES = ("matlab", "baseline", "matched")


def read(path):
    with path.open(encoding="utf-8-sig") as stream:
        keys = next(csv.reader(stream))
    values = np.loadtxt(path, delimiter=",", skiprows=1)
    return dict(zip(keys, values.T))


def fixed_case(case):
    traces = [read(AMC / f"{case}_{mode}.csv") for mode in MODES]
    for trace in traces:
        np.testing.assert_allclose(trace["t"], traces[0]["t"], atol=1e-10, rtol=0)
        trace["alpha1"] = trace["sway1"]
        trace["alpha2"] = trace["sway2"]
        trace["alpha3"] = np.pi/2 + trace["tilt"]
        trace["alpha4"] = np.pi/2 - trace["yaw"]
    return traces


def difference(x, y, key):
    delta = y[key]-x[key]
    return np.arctan2(np.sin(delta), np.cos(delta)) if key in ANGLES else delta


def overlay(traces, channels, name, elastic=True):
    ref = traces[0]
    t = ref["t"]
    fig, axes = plt.subplots(len(channels), 2, figsize=(9, 1.67*len(channels)+.65),
                             layout="constrained", sharex=True)
    for (left, right), (key, label) in zip(axes, channels):
        left.plot(t, ref[key], color=BLUE, lw=1.8, label="MATLAB · động lực học")
        if elastic:
            left.plot(t, traces[1][key], color=ORANGE, lw=1.25, ls="--", label="MuJoCo · đàn hồi")
        left.plot(t, traces[-1][key], color=GREEN, ls="none", marker="o", ms=3.7, mfc="white",
                  markevery=max(1,len(t)//24), label="MuJoCo · ràng buộc")
        right.plot(t, difference(ref,traces[-1],key), color=GREEN, lw=1.3)
        left.set_ylabel(label, fontsize=10)
        right.axhline(0, color="0.65", lw=.65, zorder=0)
        right.ticklabel_format(axis="y", style="sci", scilimits=(0,0), useMathText=True)
        for ax in (left, right):
            ax.grid(alpha=.22)
            ax.tick_params(labelsize=9)
            ax.ticklabel_format(axis="y",useOffset=False)
            ax.set_xlim(t[0],t[-1])
    axes[0,0].set_title("Giá trị tại cùng thời điểm", loc="left",fontsize=11)
    axes[0,1].set_title("MuJoCo ràng buộc − MATLAB", loc="left",fontsize=11)
    for ax in axes[-1]:
        ax.set_xlabel("Thời gian (s)")
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc="outside lower center",ncols=3,frameon=False)
    fig.savefig(TEX/"figures"/name)
    plt.close(fig)


def scientific(value):
    mantissa, exponent = f"{value:.2e}".split("e")
    return "$"+mantissa.replace(".", "{,}")+r"\times10^{"+str(int(exponent))+"}$"


def fixed_results():
    rows = []
    channels = (*ANGLES,"px","py","pz","vx","vy","vz","ax","ay","az","T1","T2",
                "c1x","c1y","c1z","c2x","c2y","c2z","length1","length2")
    cases = sorted(path.name.removesuffix("_matlab.csv") for path in AMC.glob("*_matlab.csv"))
    assert len(cases)==11
    for case in cases:
        ref, elastic, rigid = fixed_case(case)
        for mode,trace in (("baseline",elastic),("matched",rigid)):
            for field in channels:
                delta = difference(ref,trace,field)
                assert np.isfinite(delta).all()
                rows.append([case,mode,field,np.sqrt(np.mean(delta**2)),max(abs(delta))])
    with (OUT/"fixed_detail.csv").open("w",newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case","mode","field","rmse","max_abs"])
        writer.writerows(rows)
    table = []
    for i,field in enumerate(ANGLES,1):
        values = []
        for mode in MODES[1:]:
            group = [row for row in rows if row[1:3]==[mode,field]]
            values.extend(scientific(max(row[k] for row in group)) for k in (3,4))
        table.append(r"$\alpha_"+str(i)+"$ & "+" & ".join(values)+r"\\")
    (TEX/"fixed-angle-rows.tex").write_text("\\newcommand{\\angleRows}{%\n"+"\n".join(table)+"%\n}\n",encoding="utf-8")
    traces = fixed_case("seed_19709")
    overlay(fixed_case("axis_theta2"),[(key,rf"$\alpha_{i}$ (rad)") for i,key in enumerate(ANGLES,1)],"fixed_angles.pdf")
    overlay(traces,[(field,label) for field,label in zip(
        ("px","py","pz","T1","T2"),("X (m)","Y (m)","Z (m)",r"$T_1$ (N)",r"$T_2$ (N)"))],
        "fixed_load.pdf")
    print("\n".join(table))


def convergence():
    with (OUT/"winch_refinement.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    fig, axes = plt.subplots(2,2,figsize=(9,5.8), layout="constrained")
    panels = (("position","Vị trí tâm dầm (m)"),("angles","Bốn góc α (rad)"),
              ("acceleration","Gia tốc tâm dầm (m/s²)"),("tension","Lực căng (N)"))
    for ax,(group,title) in zip(axes.flat,panels):
        for variant,label,color,marker in (("original","Ban đầu",ORANGE,"o"),
                ("five_point","Sai phân 5 điểm",BLUE,"s"),
                ("reduced_inertia","5 điểm và giảm quán tính phụ",GREEN,"^")):
            subset = [r for r in rows if r["variant"]==variant and r["group"]==group]
            steps = [float(r["step_ms"]) for r in subset]
            ax.semilogy(range(len(steps)),[float(r["max_abs"]) for r in subset],
                        color=color,marker=marker,ms=4,mfc="white",label=label)
        ax.set_xticks(range(len(steps)),[f"{x:g}" for x in steps])
        ax.set_title(title,loc="left",fontsize=11)
        ax.grid(alpha=.25)
        ax.tick_params(labelsize=9)
    for ax in axes[1]:
        ax.set_xlabel("Bước RK4 (ms)")
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc="outside lower center",ncols=3,frameon=False)
    fig.savefig(TEX/"figures"/"winch_convergence.pdf")
    plt.close(fig)
    ref,sim = [read(OUT/name) for name in ("variable_trajectory.csv","winch_mujoco_500us.csv")]
    np.testing.assert_allclose(ref["t"],sim["t"],rtol=0,atol=1e-12)
    for trace in (ref,sim):
        trace["alpha4"] = trace["chi"]
    overlay((ref,sim),[(key,rf"$\alpha_{i}$ (rad)") for i,key in enumerate(ANGLES,1)],
            "winch_four_angles.pdf",elastic=False)


if __name__ == "__main__":
    fixed_results()
    convergence()
