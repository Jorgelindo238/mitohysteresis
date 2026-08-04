"""Generate corrected conceptual Figures 1 and 2 for the PLOS manuscript."""

from __future__ import annotations

import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Ellipse


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT_DIR = Path(__file__).resolve().parent
MANUSCRIPT_DIR = REPO_ROOT / "manuscript" / "figures"

GREEN = "#2D7D46"
LIGHT_GREEN = "#CFE8D4"
ORANGE = "#C65D18"
LIGHT_ORANGE = "#F8DDC7"
BLUE = "#245AA5"
LIGHT_BLUE = "#DCE9F7"
RED = "#B23A2B"
LIGHT_RED = "#F6D8D4"
GRAY = "#4E5963"


def save(fig, filename: str) -> str:
    SCRIPT_DIR.mkdir(parents=True, exist_ok=True)
    MANUSCRIPT_DIR.mkdir(parents=True, exist_ok=True)
    target = SCRIPT_DIR / filename
    manuscript_target = MANUSCRIPT_DIR / filename
    fig.savefig(target, dpi=400, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    shutil.copy2(target, manuscript_target)
    return str(target)


def _draw_tubular_network(ax, seed: int, density: int, color: str = GREEN) -> None:
    rng = np.random.default_rng(seed)
    for _ in range(density):
        x0, y0 = rng.uniform(0.06, 0.25), rng.uniform(0.18, 0.82)
        x1 = rng.uniform(0.72, 0.95)
        x = np.linspace(x0, x1, 80)
        slope = rng.uniform(-0.45, 0.45)
        baseline = y0 + slope * (x - x0)
        y = baseline + rng.uniform(0.025, 0.075) * np.sin(
            rng.uniform(1.5, 3.5) * np.pi * x + rng.uniform(0, 2 * np.pi)
        )
        mask = (y > 0.10) & (y < 0.90)
        ax.plot(x[mask], y[mask], color=color, lw=5.0, alpha=0.22, solid_capstyle="round")
        ax.plot(x[mask], y[mask], color=color, lw=2.0, alpha=0.82, solid_capstyle="round")


def _draw_fragments(ax, seed: int, count: int, orange_fraction: float) -> None:
    rng = np.random.default_rng(seed)
    for _ in range(count):
        x, y = rng.uniform(0.08, 0.92, 2)
        width = rng.uniform(0.055, 0.14)
        height = rng.uniform(0.025, 0.055)
        angle = rng.uniform(-45, 45)
        color = ORANGE if rng.random() < orange_fraction else GREEN
        patch = Ellipse(
            (x, y), width, height, angle=angle, facecolor=color, edgecolor=color,
            alpha=0.58, lw=1.0
        )
        ax.add_patch(patch)


def figure1() -> str:
    """Cell-cycle morphology schematic with a corrected, one-way timeline."""
    fig, axes = plt.subplots(1, 4, figsize=(15.6, 6.1))
    fig.subplots_adjust(left=0.025, right=0.985, bottom=0.25, top=0.84, wspace=0.025)
    phases = (
        ("G1", "Fusion-biased network", 5, 5, 0.10),
        ("G1/S", "Transient hyperfusion", 8, 3, 0.10),
        ("S/G2", "Fission increases", 3, 18, 0.68),
        ("M", "Fragmentation and partitioning", 0, 28, 1.00),
    )
    for index, (phase, subtitle, tubes, fragments, orange_fraction) in enumerate(phases):
        ax = axes[index]
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_facecolor("#FBFCFB")
        for spine in ax.spines.values():
            spine.set_color("#C9CED3")
            spine.set_linewidth(1.0)
        if tubes:
            _draw_tubular_network(ax, 101 + index, tubes)
        if fragments:
            _draw_fragments(ax, 501 + index, fragments, orange_fraction)
        if phase == "M":
            for angle in np.linspace(-65, 65, 8):
                dx = 0.28 * np.cos(np.deg2rad(angle))
                dy = 0.28 * np.sin(np.deg2rad(angle))
                ax.add_patch(
                    FancyArrowPatch(
                        (0.50, 0.50), (0.50 + dx, 0.50 + dy),
                        arrowstyle="-|>", mutation_scale=9, color="#46A8C5", lw=1.1,
                        alpha=0.65
                    )
                )
        ax.text(0.5, 1.02, phase, ha="center", va="bottom", fontsize=16, weight="bold")
        ax.text(0.5, 0.03, subtitle, ha="center", va="bottom", fontsize=10.5, color=GRAY)

    # A single correct phase sequence and a separate fusion-to-fission trend.
    overlay = fig.add_axes([0.09, 0.085, 0.82, 0.115])
    overlay.axis("off")
    overlay.add_patch(
        FancyArrowPatch(
            (0.03, 0.68), (0.97, 0.68), arrowstyle="-|>", mutation_scale=18,
            lw=6, color=ORANGE, alpha=0.55
        )
    )
    overlay.add_patch(
        FancyArrowPatch(
            (0.03, 0.68), (0.52, 0.68), arrowstyle="-", lw=6,
            color=GREEN, alpha=0.62
        )
    )
    overlay.text(0.03, 0.82, "fusion-biased", color=GREEN, fontsize=10, weight="bold")
    overlay.text(0.86, 0.82, "fission-biased", color=ORANGE, fontsize=10, weight="bold")
    for x, label in zip((0.08, 0.36, 0.64, 0.91), ("G1", "S", "G2", "M")):
        overlay.text(x, 0.13, label, ha="center", fontsize=10.5, weight="bold")
    overlay.add_patch(
        FancyArrowPatch(
            (0.04, 0.26), (0.96, 0.26), arrowstyle="-|>", mutation_scale=12,
            lw=1.5, color=GRAY
        )
    )
    fig.suptitle(
        "Phase-associated mitochondrial morphology used as the model reference",
        fontsize=16, weight="bold", y=0.965
    )
    fig.text(
        0.5, 0.015,
        "Schematic, cell-system-dependent reference; not quantitative data and not a universal phase program.",
        ha="center", fontsize=9.5, color=GRAY
    )
    return save(fig, "fig01_mitocycle_revised.png")


def _box(ax, xy, width, height, text, edge, face, fontsize=10.5, lw=1.8):
    patch = FancyBboxPatch(
        xy, width, height, boxstyle="round,pad=0.012,rounding_size=0.018",
        edgecolor=edge, facecolor=face, linewidth=lw
    )
    ax.add_patch(patch)
    ax.text(xy[0] + width / 2, xy[1] + height / 2, text, ha="center", va="center",
            fontsize=fontsize, color="#18212A", linespacing=1.25)
    return patch


def _arrow(ax, start, end, color=GRAY, label=None, rad=0.0, lw=1.7):
    arrow = FancyArrowPatch(
        start, end, arrowstyle="-|>", mutation_scale=12, linewidth=lw,
        color=color, connectionstyle=f"arc3,rad={rad}", shrinkA=2, shrinkB=2
    )
    ax.add_patch(arrow)
    if label:
        x = (start[0] + end[0]) / 2
        y = (start[1] + end[1]) / 2 + (0.025 if rad >= 0 else -0.025)
        ax.text(x, y, label, ha="center", va="center", fontsize=8.7, color=color,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.9))


def _poly_arrow(ax, points, color=GRAY, label=None, label_xy=None, lw=1.7):
    """Draw a routed connection and put an arrowhead on its final segment."""
    for start, end in zip(points[:-2], points[1:-1]):
        ax.plot((start[0], end[0]), (start[1], end[1]), color=color, lw=lw)
    _arrow(ax, points[-2], points[-1], color=color, lw=lw)
    if label and label_xy:
        ax.text(
            label_xy[0], label_xy[1], label, color=color, fontsize=8.7,
            ha="center", va="center",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.92),
        )


def figure2() -> str:
    """Full feedforward-feedback interconnection of the revised flux model."""
    fig, ax = plt.subplots(figsize=(16.2, 9.8))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.02, 0.96, "Reference and controller", color=GREEN, fontsize=11.5, weight="bold")
    ax.text(0.42, 0.96, "Biophysical plant", color=BLUE, fontsize=11.5, weight="bold")
    ax.text(0.02, 0.40, "Selector and uncertainty", color=RED, fontsize=11.5, weight="bold")

    _box(ax, (0.02, 0.77), 0.15, 0.14,
         "$G_{sp}(t)$, $R(t)$, $D(t)$\ncell-cycle reference", GREEN, LIGHT_GREEN)
    _box(ax, (0.21, 0.77), 0.14, 0.14,
         "$e_G=G_{sp}-\\hat G$\n$P_{sp}=P_0+a_RR+K_Ge_G$", GREEN, LIGHT_GREEN, 10)
    _box(ax, (0.39, 0.77), 0.17, 0.14,
         "$e_P=(P_{sp}-\\hat P)/P_0$\n$u_{raw}=u_{ff}+a_uR+K_Pe_P$", ORANGE, LIGHT_ORANGE, 10)
    _box(ax, (0.60, 0.77), 0.12, 0.14,
         "$u_{eff}=(1-k_WW)$\n$\\times\\,clip(u_{raw})$", ORANGE, LIGHT_ORANGE, 10)

    _box(ax, (0.42, 0.49), 0.30, 0.20,
         "shared protonic flux\n$j_H=j_{pump}-j_{ATP}-j_{leak}$\n"
         "$\\dot V=j_H-j_{ion}$\n"
         "$\\dot{\\Delta pH}=[\\eta_H(a/v)j_H-k_{Hex}H]/\\gamma_T$",
         BLUE, LIGHT_BLUE, 10.5)
    _box(ax, (0.77, 0.49), 0.20, 0.20,
         "plant-state outputs\n$[V,\\Delta pH,G,\\rho]^T$\n\n"
         "$H=\\gamma_T\\Delta pH$\n$P=V+H$", BLUE, LIGHT_BLUE, 10.5)
    _box(ax, (0.18, 0.49), 0.18, 0.20,
         "geometry maps\n$a(G)$ area/capacitance\n$v(G)$ matrix buffer\n"
         "$c(G)$ cristae density\n$\\ell(G)$ leak density", GREEN, LIGHT_GREEN, 9.8)

    _box(ax, (0.02, 0.17), 0.20, 0.16,
         "disturbance $\\sigma$\nredox availability, leak,\ndamage and selector input",
         RED, LIGHT_RED, 9.8)
    _box(ax, (0.28, 0.14), 0.25, 0.21,
         "nonlinear selector\n$\\tau_W\\dot W=S[(\\alpha_\\sigma\\sigma+\\alpha_\\rho\\hat\\rho$\n"
         "$+\\alpha_G[e_G]_++\\alpha_P[1-\\eta_P]_+$\n"
         "$+\\alpha_WW-\\theta)/w]-W$", RED, LIGHT_RED, 9.5)
    _box(ax, (0.59, 0.15), 0.17, 0.18,
         "ideal observer (base case)\n$\\hat V$; $\\widehat{\\Delta pH}$; $\\hat G$; $\\hat\\rho$\n"
         "supplies $\\hat P$ and $\\hat G$\nto the two comparisons",
         GRAY, "#ECEFF1", 9.5)
    _box(ax, (0.81, 0.14), 0.16, 0.20,
         "derived readouts\n$\\eta_P=P/P_{sp}$ (control)\n$\\chi_H=H/P$ (bounded)\n"
         "$h=P/V$ (descriptive only)", BLUE, LIGHT_BLUE, 9.6)

    _arrow(ax, (0.17, 0.84), (0.21, 0.84), GREEN)
    _arrow(ax, (0.35, 0.84), (0.39, 0.84), GREEN)
    _arrow(ax, (0.56, 0.84), (0.60, 0.84), ORANGE)
    _arrow(ax, (0.66, 0.77), (0.60, 0.69), ORANGE, "$u_{eff}$")
    _arrow(ax, (0.72, 0.59), (0.77, 0.59), BLUE)
    _arrow(ax, (0.36, 0.59), (0.42, 0.59), GREEN, "physical coupling")
    _arrow(ax, (0.87, 0.49), (0.87, 0.34), BLUE)
    _arrow(ax, (0.81, 0.24), (0.76, 0.24), BLUE)
    _arrow(ax, (0.67, 0.33), (0.53, 0.31), GRAY, "estimated states", rad=-0.08)
    _poly_arrow(
        ax,
        ((0.48, 0.35), (0.745, 0.43), (0.745, 0.84), (0.72, 0.84)),
        RED,
        "$W$: actuator authority",
        (0.62, 0.405),
    )
    _arrow(ax, (0.22, 0.25), (0.28, 0.25), RED)
    _poly_arrow(
        ax,
        ((0.12, 0.33), (0.12, 0.435), (0.40, 0.435), (0.44, 0.49)),
        RED,
        "$\\sigma$: redox/leak/damage",
        (0.27, 0.455),
    )
    _arrow(ax, (0.40, 0.35), (0.40, 0.39), RED, "+$\\alpha_WW$")
    _arrow(ax, (0.40, 0.39), (0.46, 0.35), RED, None, rad=-0.85)
    _poly_arrow(
        ax,
        ((0.10, 0.77), (0.10, 0.72), (0.83, 0.72), (0.83, 0.69)),
        GREEN,
        "$G_{sp}\\rightarrow G_\\infty$ feedforward",
        (0.28, 0.735),
        lw=1.4,
    )

    ax.text(
        0.02, 0.045,
        "Solid boxes distinguish imposed inputs, controller signals, integrated states and derived readouts. "
        "Only W→pump authority is a direct selector-to-plant path.",
        fontsize=9.5, color=GRAY
    )
    fig.suptitle(
        "Feedforward–feedback architecture with shared protonic flux and selective override",
        fontsize=16, weight="bold", y=0.995
    )
    return save(fig, "fig02_control_architecture_revised.png")


def main() -> dict[str, str]:
    return {"Fig1": figure1(), "Fig2": figure2()}


if __name__ == "__main__":
    print(main())
