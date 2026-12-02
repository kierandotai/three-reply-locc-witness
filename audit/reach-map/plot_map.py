"""Draw the full physical domain and a detail of the advantage region."""

import matplotlib
import numpy as np
import sympy as sp

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MultipleLocator


def plot(root, p, t, z, rad, original, peak):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.labelcolor": "#172934",
        "text.color": "#172934",
        "xtick.color": "#334a57",
        "ytick.color": "#334a57",
        "axes.edgecolor": "#869ba5",
        "svg.fonttype": "none",
        "svg.hashsalt": "werner-reach",
    })
    boundary = np.genfromtxt(root / "boundary.csv", delimiter=",", names=True)
    x_left, x_right = boundary["p_lower"], boundary["p_upper"]
    y = boundary["lambda"]
    x_loop = np.r_[x_left, x_right[::-1]]
    y_loop = np.r_[y, y[::-1]]
    xlim, ylim = (0.778, 0.814), (0.296, 0.402)
    outline, accent = "#00656d", "#b63722"

    fig = plt.figure(figsize=(10.9, 5.5), facecolor="white", layout="constrained")
    fig.get_layout_engine().set(w_pad=.15, h_pad=.12)
    axes = fig.add_gridspec(2, 2, height_ratios=(1, 0.105), width_ratios=(1, 1.62))
    full = fig.add_subplot(axes[0, 0])
    detail = fig.add_subplot(axes[0, 1])
    legend = fig.add_subplot(axes[1, :])
    legend.set_axis_off()
    fig.suptitle("Reach of the fixed Werner three-reply protocol",
                 x=.03, ha="left", fontsize=18, fontweight="bold")

    for ax, title in ((full, "Full physical domain"), (detail, "Advantage region detail")):
        ax.set_title(title, loc="left", fontsize=12, fontweight="bold", pad=10)
        ax.set_xlabel(r"Triplet prior $p$")
        ax.set_ylabel(r"Smaller Schmidt probability $\lambda$")
        ax.grid(color="#dce6e9", linewidth=.65)
        ax.set_axisbelow(True)
        ax.tick_params(length=3.5, width=.7)

    full.set(xlim=(0, 1), ylim=(0, .5))
    full.xaxis.set_major_locator(MultipleLocator(.2))
    full.yaxis.set_major_locator(MultipleLocator(.1))
    full.fill(x_loop, y_loop, color="#389ca0", zorder=3)
    full.plot(x_loop, y_loop, color=outline, linewidth=1.3, zorder=4)
    full.add_patch(Rectangle((xlim[0], ylim[0]), xlim[1] - xlim[0], ylim[1] - ylim[0],
                             fill=False, color="#546d78", linestyle=(0, (2, 2)),
                             linewidth=1, zorder=5))

    detail.set(xlim=xlim, ylim=ylim)
    detail.xaxis.set_major_locator(MultipleLocator(.01))
    detail.yaxis.set_major_locator(MultipleLocator(.02))
    p_grid, lambda_grid = np.meshgrid(np.linspace(*xlim, 721), np.linspace(*ylim, 721))
    t_grid = np.sqrt(lambda_grid / (1 - lambda_grid))
    z_values = sp.lambdify((p, t), z, "numpy")(p_grid, t_grid)
    rad_values = sp.lambdify((p, t), rad, "numpy")(p_grid, t_grid)
    gain = (z_values - np.sqrt(rad_values)) * (1e6 / 3)
    levels = np.linspace(0, .82, 22)
    shaded = detail.contourf(p_grid, lambda_grid, gain, levels=levels,
                             cmap="YlGnBu", zorder=2)
    detail.contour(p_grid, lambda_grid, gain, levels=(.2, .4, .6, .8),
                   colors="#295465", linewidths=.46, alpha=.65, zorder=3)
    detail.plot(x_loop, y_loop, color=outline, linewidth=1.4, zorder=4)

    p0, t0 = map(float, original)
    p_best, t_best = map(float, peak)
    # The reference parameters and the peak are distinct in the zoom.
    for ax in (full, detail):
        ax.plot(p0, t0**2 / (1 + t0**2), marker="o", markersize=5.5,
                markerfacecolor="white", markeredgecolor=accent,
                markeredgewidth=1.5, linestyle="none", zorder=6)
    detail.plot(p_best, t_best**2 / (1 + t_best**2), marker="D", markersize=5.5,
                markerfacecolor="#ffcb57", markeredgecolor="#1a343e",
                markeredgewidth=1, linestyle="none", zorder=6)

    colorbar = fig.colorbar(shaded, ax=detail, ticks=(0, .2, .4, .6, .8), pad=.035)
    colorbar.set_label("Score advantage (×10⁻⁶)")
    colorbar.outline.set_linewidth(.65)
    legend.legend(handles=[
        Line2D([], [], color=outline, linewidth=1.4, label="Zero gap · sampled algebraic boundary"),
        Line2D([], [], color=accent, marker="o", markerfacecolor="white", linestyle="none",
               markeredgewidth=1.5, label="Reference parameters"),
        Line2D([], [], color="#1a343e", marker="D", markerfacecolor="#ffcb57",
               linestyle="none", label="Numerical peak"),
    ], ncol=3, loc="center", frameon=False, handletextpad=.6, columnspacing=2.4)

    fig.savefig(root / "werner-reach.png", dpi=240)
    fig.savefig(root / "werner-reach.svg", metadata={"Date": None})
    plt.close(fig)
