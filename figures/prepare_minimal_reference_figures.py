"""Generate the vector-derived Figure 1 schematic and sync canonical Figure 1/2 assets.

Figure 1 is rendered programmatically in Matplotlib at 300 DPI (175 x 66 mm)
with no external raster or AI-generated assets. Figure 2 is rendered title-free
by `figures/generate_electrochemical_replan.py` and copied byte-for-byte so all
contract copies stay identical.
"""

from __future__ import annotations

from pathlib import Path
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch, Polygon
import numpy as np
from PIL import Image
from scipy.interpolate import make_interp_spline


ROOT = Path(__file__).resolve().parents[1]
REFERENCE_DIR = ROOT / "figures" / "reference"
PLOS_DIR = ROOT / "manuscript" / "plos_figures"
SREP_DIR = ROOT / "figures" / "scientific_reports"

FIG1_PNG_TARGETS = (
    REFERENCE_DIR / "Fig1_reference.png",
    REFERENCE_DIR / "Fig1_reference_minimal.png",
    PLOS_DIR / "Fig1.png",
    SREP_DIR / "Fig1.png",
)
FIG1_TIFF_TARGETS = (
    PLOS_DIR / "Fig1.tif",
    SREP_DIR / "Fig1.tiff",
)

FIG2_RENDER = (
    ROOT
    / "figures"
    / "electrochemical_replan"
    / "Fig2_minimal_electrochemical_control_proposal.png"
)
FIG2_OUTPUTS = (
    REFERENCE_DIR / "Fig2_reference.png",
    REFERENCE_DIR / "Fig2_reference_minimal.png",
    ROOT / "figures" / "fig02_control_architecture_revised.png",
    ROOT / "manuscript" / "figures" / "fig02_control_architecture_revised.png",
    PLOS_DIR / "Fig2.png",
    SREP_DIR / "Fig2.png",
)
FIG2_TIFF_TARGETS = (
    PLOS_DIR / "Fig2.tif",
    SREP_DIR / "Fig2.tiff",
)

DPI = 300
MAX_WIDTH_PX = int(round(178.0 / 25.4 * DPI))  # <= 180 mm at 300 DPI
MAX_HEIGHT_PX = 2625

INK = "#17212B"
MUTED = "#52606D"
CARD_EDGE = "#CBD3DA"
CARD_BG = "#FAFBFD"
PHASE_COLORS = ("#176B3A", "#238C7E", "#D9901A", "#C6532D")
GREEN_OUTER = "#1B6B3A"
GREEN_FILL = "#4FA66B"
GREEN_CORE = "#9FD8AF"
ORANGE_OUTER = "#C6532D"
ORANGE_FILL = "#F09352"
ORANGE_CORE = "#FAD0AE"


def _draw_tubule(
    ax: plt.Axes,
    ctrl_pts: list[tuple[float, float]],
    *,
    lw: float = 3.2,
    outer: str = GREEN_OUTER,
    fill: str = GREEN_FILL,
    core: str = GREEN_CORE,
    zorder: int = 3,
) -> None:
    """Draw a smooth vector mitochondrial tubule with outer membrane and lumen."""

    pts = np.asarray(ctrl_pts, dtype=float)
    t = np.linspace(0.0, 1.0, len(pts))
    t_fine = np.linspace(0.0, 1.0, 90)
    k = min(3, len(pts) - 1)
    xs = make_interp_spline(t, pts[:, 0], k=k)(t_fine)
    ys = make_interp_spline(t, pts[:, 1], k=k)(t_fine)
    ax.plot(
        xs,
        ys,
        color=outer,
        lw=lw + 1.15,
        solid_capstyle="round",
        solid_joinstyle="round",
        zorder=zorder,
    )
    ax.plot(
        xs,
        ys,
        color=fill,
        lw=lw,
        solid_capstyle="round",
        solid_joinstyle="round",
        zorder=zorder + 0.1,
    )
    ax.plot(
        xs,
        ys,
        color=core,
        lw=lw * 0.34,
        solid_capstyle="round",
        solid_joinstyle="round",
        alpha=0.85,
        zorder=zorder + 0.2,
    )


def _draw_ovoid(
    ax: plt.Axes,
    cx: float,
    cy: float,
    rx: float,
    ry: float,
    angle: float,
    *,
    outer: str = ORANGE_OUTER,
    fill: str = ORANGE_FILL,
    core: str = ORANGE_CORE,
    zorder: int = 4,
) -> None:
    """Draw a crisp vector ovoid mitochondrion with inner highlight."""

    body = Ellipse(
        (cx, cy),
        width=2.0 * rx,
        height=2.0 * ry,
        angle=angle,
        facecolor=fill,
        edgecolor=outer,
        linewidth=0.85,
        zorder=zorder,
    )
    ax.add_patch(body)
    highlight = Ellipse(
        (cx, cy),
        width=1.15 * rx,
        height=0.72 * ry,
        angle=angle,
        facecolor=core,
        edgecolor="none",
        alpha=0.75,
        zorder=zorder + 0.1,
    )
    ax.add_patch(highlight)


def _card_coords(
    card_x: float, card_y: float, card_w: float, card_h: float, u: float, v: float
) -> tuple[float, float]:
    """Map normalized interior coordinates (u, v) in [0, 1]^2 into figure axes."""

    return (
        card_x + (0.08 + 0.84 * u) * card_w,
        card_y + (0.19 + 0.72 * v) * card_h,
    )


def _pts(
    card_x: float,
    card_y: float,
    card_w: float,
    card_h: float,
    uv_list: list[tuple[float, float]],
) -> list[tuple[float, float]]:
    return [_card_coords(card_x, card_y, card_w, card_h, u, v) for u, v in uv_list]


def generate_fig1_schematic() -> Path:
    """Render title-free Figure 1 (175 x 66 mm, 300 DPI) in pure Matplotlib."""

    plt.rcParams.update({"font.family": "DejaVu Sans"})
    # 175 mm x 66 mm -> 6.890 in x 2.598 in -> 2067 x 780 px at 300 DPI
    fig = plt.figure(figsize=(6.89, 2.60), dpi=DPI, facecolor="white")
    ax = fig.add_axes((0.0, 0.0, 1.0, 1.0))
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.set_axis_off()

    phases = (
        ("G1", "Fusion-biased network"),
        ("G1/S", "Transient hyperfusion"),
        ("S/G2", "Increasing fission"),
        ("M", "Fragmentation and partitioning"),
    )

    margin_x = 0.022
    gap_x = 0.018
    card_w = (1.0 - 2.0 * margin_x - 3.0 * gap_x) / 4.0
    card_y = 0.305
    card_h = 0.565
    card_xs = [margin_x + i * (card_w + gap_x) for i in range(4)]
    card_centers = [x + 0.5 * card_w for x in card_xs]

    for index, ((phase, subtitle), cx, x0) in enumerate(
        zip(phases, card_centers, card_xs, strict=True)
    ):
        ax.text(
            cx,
            0.915,
            phase,
            ha="center",
            va="center",
            fontsize=10.5,
            fontweight="bold",
            color=PHASE_COLORS[index],
        )
        card = FancyBboxPatch(
            (x0, card_y),
            card_w,
            card_h,
            boxstyle="round,pad=0.0,rounding_size=0.014",
            facecolor=CARD_BG,
            edgecolor=CARD_EDGE,
            linewidth=1.0,
            zorder=1,
        )
        ax.add_patch(card)
        ax.text(
            cx,
            card_y + 0.048,
            subtitle,
            ha="center",
            va="center",
            fontsize=6.5,
            color=INK,
        )

    # Panel 0: G1 — elongated, gently curved fusion-biased green tubules
    x0 = card_xs[0]
    g1_tubules = (
        [(0.06, 0.85), (0.32, 0.91), (0.58, 0.82), (0.86, 0.90)],
        [(0.18, 0.58), (0.44, 0.72), (0.68, 0.70), (0.90, 0.56)],
        [(0.08, 0.35), (0.36, 0.42), (0.65, 0.49), (0.94, 0.39)],
        [(0.10, 0.27), (0.38, 0.21), (0.64, 0.26), (0.86, 0.16)],
        [(0.05, 0.06), (0.30, 0.14), (0.56, 0.31), (0.88, 0.43)],
    )
    for curve in g1_tubules:
        _draw_tubule(ax, _pts(x0, card_y, card_w, card_h, curve), lw=2.8)
    for u, v, ang in ((0.08, 0.68, 12), (0.90, 0.73, 28), (0.68, 0.08, 18)):
        px, py = _card_coords(x0, card_y, card_w, card_h, u, v)
        _draw_ovoid(
            ax,
            px,
            py,
            0.0115,
            0.016,
            ang,
            outer=GREEN_OUTER,
            fill=GREEN_FILL,
            core=GREEN_CORE,
        )

    # Panel 1: G1/S — dense interconnected hyperfused green network
    x1 = card_xs[1]
    g1s_tubules = (
        [(0.05, 0.78), (0.30, 0.82), (0.60, 0.76), (0.94, 0.86)],
        [(0.12, 0.93), (0.36, 0.74), (0.66, 0.62), (0.92, 0.48)],
        [(0.04, 0.54), (0.32, 0.64), (0.62, 0.68), (0.95, 0.65)],
        [(0.08, 0.67), (0.34, 0.48), (0.65, 0.55), (0.90, 0.75)],
        [(0.06, 0.38), (0.35, 0.51), (0.68, 0.44), (0.93, 0.34)],
        [(0.14, 0.45), (0.42, 0.34), (0.72, 0.22), (0.94, 0.26)],
        [(0.06, 0.14), (0.34, 0.08), (0.64, 0.20), (0.88, 0.07)],
    )
    for curve in g1s_tubules:
        _draw_tubule(ax, _pts(x1, card_y, card_w, card_h, curve), lw=2.9)
    px, py = _card_coords(x1, card_y, card_w, card_h, 0.84, 0.92)
    _draw_ovoid(
        ax,
        px,
        py,
        0.011,
        0.015,
        -25,
        outer=GREEN_OUTER,
        fill=GREEN_FILL,
        core=GREEN_CORE,
    )
    px, py = _card_coords(x1, card_y, card_w, card_h, 0.16, 0.27)
    _draw_ovoid(ax, px, py, 0.012, 0.014, 8)

    # Panel 2: S/G2 — remodeling mix of shorter tubules and emerging fragments
    x2 = card_xs[2]
    sg2_tubules = (
        [(0.10, 0.66), (0.38, 0.59), (0.64, 0.49), (0.86, 0.52)],
        [(0.10, 0.31), (0.40, 0.29), (0.68, 0.35), (0.90, 0.44)],
        [(0.08, 0.20), (0.20, 0.08), (0.32, 0.02)],
    )
    for curve in sg2_tubules:
        _draw_tubule(ax, _pts(x2, card_y, card_w, card_h, curve), lw=2.7)
    sg2_green_ovoids = (
        (0.14, 0.56, -20),
        (0.56, 0.41, 10),
        (0.60, 0.10, 5),
        (0.92, 0.06, -15),
    )
    for u, v, ang in sg2_green_ovoids:
        px, py = _card_coords(x2, card_y, card_w, card_h, u, v)
        _draw_ovoid(
            ax,
            px,
            py,
            0.011,
            0.015,
            ang,
            outer=GREEN_OUTER,
            fill=GREEN_FILL,
            core=GREEN_CORE,
        )
    sg2_orange_ovoids = (
        (0.32, 0.91, -18),
        (0.36, 0.81, 6),
        (0.68, 0.91, 22),
        (0.84, 0.62, -32),
        (0.76, 0.52, -26),
        (0.12, 0.43, 32),
        (0.46, 0.21, 36),
        (0.86, 0.32, -16),
        (0.14, 0.09, 14),
    )
    for u, v, ang in sg2_orange_ovoids:
        px, py = _card_coords(x2, card_y, card_w, card_h, u, v)
        _draw_ovoid(ax, px, py, 0.0115, 0.015, ang)

    # Panel 3: M — fragmented orange mitochondria partitioning into two daughter clusters
    x3 = card_xs[3]
    mid_x = x3 + 0.5 * card_w
    ax.plot(
        [mid_x, mid_x],
        [card_y + 0.12, card_y + card_h - 0.04],
        color="#B8C2CC",
        lw=0.9,
        ls="--",
        zorder=2,
    )
    # Subtle paired outward partitioning cues (clean, self-explanatory, no clutter)
    for dx in (-0.018, 0.018):
        ax.add_patch(
            FancyArrowPatch(
                (mid_x + 0.25 * dx, card_y + 0.54 * card_h),
                (mid_x + 1.85 * dx, card_y + 0.54 * card_h),
                arrowstyle="-|>",
                mutation_scale=7.5,
                lw=0.95,
                color="#8292A1",
                zorder=2,
            )
        )
    m_fragments = (
        # Left daughter cluster
        (0.14, 0.87, 25),
        (0.32, 0.91, -8),
        (0.10, 0.67, 10),
        (0.30, 0.71, -30),
        (0.18, 0.46, -45),
        (0.36, 0.38, 18),
        (0.12, 0.20, -15),
        (0.28, 0.14, 24),
        (0.38, 0.22, -10),
        (0.20, 0.06, 35),
        # Right daughter cluster
        (0.68, 0.89, 28),
        (0.86, 0.85, -18),
        (0.66, 0.69, -22),
        (0.88, 0.64, 15),
        (0.74, 0.50, 38),
        (0.90, 0.40, -12),
        (0.64, 0.26, -24),
        (0.82, 0.20, 14),
        (0.72, 0.10, -8),
        (0.90, 0.12, 42),
    )
    for u, v, ang in m_fragments:
        px, py = _card_coords(x3, card_y, card_w, card_h, u, v)
        _draw_ovoid(ax, px, py, 0.0095, 0.0135, ang)

    # Bottom fusion-to-fission gradient bar
    bar_x0 = card_xs[0] + 0.045
    bar_x1 = card_xs[-1] + card_w - 0.055
    bar_y0 = 0.182
    bar_h = 0.022
    cmap = LinearSegmentedColormap.from_list(
        "fusion_fission",
        [PHASE_COLORS[0], PHASE_COLORS[1], PHASE_COLORS[2], PHASE_COLORS[3]],
    )
    gradient = np.linspace(0.0, 1.0, 512).reshape(1, -1)
    ax.imshow(
        gradient,
        aspect="auto",
        cmap=cmap,
        extent=(bar_x0, bar_x1, bar_y0, bar_y0 + bar_h),
        zorder=2,
    )
    # Arrowhead at right end of gradient bar
    tip_w = 0.014
    tip_h = 0.012
    arrow_head = Polygon(
        [
            (bar_x1 - 0.001, bar_y0 - tip_h),
            (bar_x1 + tip_w, bar_y0 + 0.5 * bar_h),
            (bar_x1 - 0.001, bar_y0 + bar_h + tip_h),
        ],
        closed=True,
        facecolor=PHASE_COLORS[3],
        edgecolor="none",
        zorder=3,
    )
    ax.add_patch(arrow_head)
    ax.text(
        bar_x0,
        bar_y0 + bar_h + 0.020,
        "fusion-biased",
        ha="left",
        va="bottom",
        fontsize=8.8,
        fontweight="bold",
        color=PHASE_COLORS[0],
    )
    ax.text(
        bar_x1 + tip_w,
        bar_y0 + bar_h + 0.020,
        "fission-biased",
        ha="right",
        va="bottom",
        fontsize=8.8,
        fontweight="bold",
        color=PHASE_COLORS[3],
    )

    # Aligned cell-cycle timeline axis directly beneath the gradient bar
    axis_y = 0.146
    ax.add_patch(
        FancyArrowPatch(
            (bar_x0, axis_y),
            (bar_x1 + tip_w, axis_y),
            arrowstyle="-|>",
            mutation_scale=9.5,
            linewidth=1.25,
            color="#3B4754",
            zorder=3,
        )
    )
    for index, ((phase, _), cx) in enumerate(zip(phases, card_centers, strict=True)):
        ax.plot(
            [cx, cx],
            [axis_y - 0.010, axis_y + 0.010],
            color=PHASE_COLORS[index],
            lw=1.3,
            zorder=4,
        )
        ax.text(
            cx,
            0.095,
            phase,
            ha="center",
            va="center",
            fontsize=8.8,
            fontweight="bold",
            color=INK,
        )

    ax.text(
        0.5,
        0.028,
        "Qualitative, cell-system-dependent schematic; not quantitative data and not a universal phase program.",
        ha="center",
        va="center",
        fontsize=7.2,
        color=MUTED,
    )

    REFERENCE_DIR.mkdir(parents=True, exist_ok=True)
    canonical_png = REFERENCE_DIR / "Fig1_reference.png"
    fig.savefig(canonical_png, dpi=DPI, facecolor="white")
    plt.close(fig)

    with Image.open(canonical_png) as raw:
        rgb = raw.convert("RGB")
        if rgb.width > MAX_WIDTH_PX or rgb.height > MAX_HEIGHT_PX:
            rgb.thumbnail((MAX_WIDTH_PX, MAX_HEIGHT_PX), Image.Resampling.LANCZOS)
        rgb.save(canonical_png, format="PNG", dpi=(DPI, DPI))
        for target in FIG1_PNG_TARGETS[1:]:
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(canonical_png, target)
            print(f"Wrote: {target}")
        for target in FIG1_TIFF_TARGETS:
            target.parent.mkdir(parents=True, exist_ok=True)
            rgb.save(
                target,
                format="TIFF",
                dpi=(DPI, DPI),
                compression="tiff_lzw",
            )
            print(f"Wrote: {target}")
    print(f"Wrote: {canonical_png}")
    return canonical_png


def copy_reference(source: Path, target: Path) -> Path:
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)
    print(f"Wrote: {target}")
    return target


def sync_fig2_outputs() -> Path | None:
    if not FIG2_RENDER.exists():
        return None
    for target in FIG2_OUTPUTS:
        copy_reference(FIG2_RENDER, target)
    with Image.open(FIG2_RENDER) as image:
        prepared = image.convert("RGB")
        if prepared.width > MAX_WIDTH_PX or prepared.height > MAX_HEIGHT_PX:
            prepared.thumbnail((MAX_WIDTH_PX, MAX_HEIGHT_PX), Image.Resampling.LANCZOS)
        for target in FIG2_TIFF_TARGETS:
            target.parent.mkdir(parents=True, exist_ok=True)
            prepared.save(
                target,
                format="TIFF",
                dpi=(DPI, DPI),
                compression="tiff_lzw",
            )
            print(f"Wrote: {target}")
    return REFERENCE_DIR / "Fig2_reference_minimal.png"


def main() -> dict[str, str]:
    outputs: dict[str, Path] = {
        "Fig1": generate_fig1_schematic(),
    }
    fig2_minimal = sync_fig2_outputs()
    if fig2_minimal is not None:
        outputs["Fig2"] = fig2_minimal
    return {name: str(path) for name, path in outputs.items()}


if __name__ == "__main__":
    main()
