"""Direct overlays and signed residuals for the crane benchmarks."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


COLORS = ("#1D5B9C", "#BD502E", "#197465")


def plot_comparison(t, a, b, panels, target, offset_fields=()):
    """Use the same channel colors in the overlaid and residual traces."""
    fig, axes = plt.subplots(len(panels), 2, sharex=True, figsize=(8.9, 1.3+1.35*len(panels)),
                             layout="constrained")
    axes[0, 0].set_title("Đường liền MATLAB  ·  Vòng tròn MuJoCo",
                         loc="left", fontweight="bold", fontsize=10)
    axes[0, 1].set_title("Sai số MuJoCo − MATLAB", loc="left", fontweight="bold", fontsize=11)
    for (left, right), (fields, labels, unit) in zip(axes, panels):
        for i, (field, label) in enumerate(zip(fields, labels)):
            color = COLORS[i]
            base = a[field][0] if field in offset_fields else 0
            left.plot(t, a[field]-base, color=color, lw=1.5)
            left.plot(t, b[field]-base, color=color, ls="none", marker="o", ms=3.6,
                      markerfacecolor="white", markeredgewidth=.9, markevery=max(1, len(t)//19))
            right.plot(t, b[field]-a[field], color=color, lw=1.2, label=label)
        handles = [Line2D([], [], color=COLORS[i], label=label) for i,label in enumerate(labels)]
        left.legend(handles=handles, loc="best", frameon=True, fontsize=8, ncols=len(labels))
        for ax in (left, right):
            ax.set_ylabel(unit)
            ax.grid(alpha=.2)
            ax.tick_params(labelsize=8)
        right.axhline(0, color=".65", lw=.7, zorder=0)
        right.ticklabel_format(axis="y", style="sci", scilimits=(-2, 3), useMathText=True)
    for ax in axes[-1]:
        ax.set_xlabel("Thời gian (s)")
    fig.legend([Line2D([], [], color=".2"), Line2D([], [], color=".2", marker="o",
                markerfacecolor="white", ls="none")],
               ["Dynamic Model tính bằng MATLAB", "Kết quả chạy mô phỏng MuJoCo"],
               loc="outside lower center", ncols=2, frameon=False, fontsize=10)
    fig.savefig(target)
    plt.close(fig)

