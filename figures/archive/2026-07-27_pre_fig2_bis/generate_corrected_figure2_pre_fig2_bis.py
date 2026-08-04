"""Generate the corrected Figure 2 control-architecture schematic.

The figure is intentionally a contract diagram rather than a simulation plot.
It separates:

* imposed inputs (u_R, u_L, u_D, u_S, u_K);
* experimentally measured observables;
* model-defined latent states (W and rho); and
* derived energetic readouts.

Before replacing the canonical reference, the script preserves the exact
previous user-supplied image in a dated archive.  Re-running the script is
idempotent: an existing archive is never overwritten.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "figures" / "reference" / "Fig2_reference.png"
ARCHIVE = (
    ROOT
    / "figures"
    / "archive"
    / "2026-07-27_pre_notation_correction"
    / "Fig2_user_reference.png"
)
OUTPUTS = (
    REFERENCE,
    ROOT / "figures" / "fig02_control_architecture_revised.png",
    ROOT / "manuscript" / "figures" / "fig02_control_architecture_revised.png",
    ROOT / "manuscript" / "plos_figures" / "Fig2.png",
)
PLOS_TIFF = ROOT / "manuscript" / "plos_figures" / "Fig2.tif"
FIG1_REFERENCE = ROOT / "figures" / "reference" / "Fig1_reference.png"
FIG1_OUTPUTS = (
    ROOT / "figures" / "fig01_mitocycle_revised.png",
    ROOT / "manuscript" / "figures" / "fig01_mitocycle_revised.png",
)


# Colour roles intentionally match the prior user-supplied schematic.
GREEN = "#0A6723"
GREEN_FILL = "#F1F9F2"
BLUE = "#0B4DA2"
BLUE_FILL = "#F1F6FD"
ORANGE = "#C94A00"
ORANGE_FILL = "#FFF5ED"
RED = "#B51F13"
RED_FILL = "#FFF2F0"
INK = "#17212B"
GREY = "#526171"
GREY_FILL = "#F5F6F7"
PANEL_GREEN = "#F3FAF3"
PANEL_BLUE = "#F2F7FD"
PANEL_ORANGE = "#FFF7F0"


def add_box(
    ax,
    xy,
    width,
    height,
    *,
    title,
    lines,
    edge,
    face,
    title_size=10.4,
    body_size=8.6,
    linewidth=1.8,
    title_y=0.78,
):
    """Add a rounded information box and return its geometry."""
    x, y = xy
    patch = FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle="round,pad=0.012,rounding_size=0.012",
        linewidth=linewidth,
        edgecolor=edge,
        facecolor=face,
        zorder=3,
    )
    ax.add_patch(patch)
    ax.text(
        x + width / 2,
        y + height * title_y,
        title,
        ha="center",
        va="center",
        fontsize=title_size,
        fontweight="bold",
        color=edge,
        zorder=4,
    )
    n = len(lines)
    if n:
        top = y + height * (title_y - 0.20)
        bottom = y + height * 0.14
        ys = [top] if n == 1 else [
            top - i * (top - bottom) / (n - 1) for i in range(n)
        ]
        for line, yy in zip(lines, ys):
            if isinstance(line, tuple):
                text, colour, style = line
            else:
                text, colour, style = line, INK, "normal"
            ax.text(
                x + width / 2,
                yy,
                text,
                ha="center",
                va="center",
                fontsize=body_size,
                color=colour,
                style=style,
                zorder=4,
            )
    return (x, y, width, height)


def add_arrow(
    ax,
    start,
    end,
    *,
    colour=INK,
    label=None,
    label_offset=(0, 0),
    linewidth=1.7,
    style="-|>",
    linestyle="-",
    connectionstyle="arc3,rad=0",
    mutation_scale=13,
    zorder=5,
):
    """Add a labelled flow arrow."""
    arrow = FancyArrowPatch(
        start,
        end,
        arrowstyle=style,
        mutation_scale=mutation_scale,
        linewidth=linewidth,
        color=colour,
        linestyle=linestyle,
        connectionstyle=connectionstyle,
        shrinkA=0,
        shrinkB=0,
        zorder=zorder,
    )
    ax.add_patch(arrow)
    if label:
        mx = (start[0] + end[0]) / 2 + label_offset[0]
        my = (start[1] + end[1]) / 2 + label_offset[1]
        ax.text(
            mx,
            my,
            label,
            ha="center",
            va="center",
            fontsize=7.7,
            color=colour,
            zorder=zorder + 1,
            bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.92),
        )


def add_poly_arrow(
    ax,
    points,
    *,
    colour=INK,
    label=None,
    label_xy=None,
    linewidth=1.7,
    linestyle="-",
    zorder=2,
):
    """Draw an orthogonal routed arrow that stays out of information boxes."""
    for index, (start, end) in enumerate(zip(points[:-1], points[1:])):
        is_last = index == len(points) - 2
        add_arrow(
            ax,
            start,
            end,
            colour=colour,
            linewidth=linewidth,
            style="-|>" if is_last else "-",
            linestyle=linestyle,
            mutation_scale=12,
            zorder=zorder,
        )
    if label and label_xy:
        ax.text(
            label_xy[0],
            label_xy[1],
            label,
            ha="center",
            va="center",
            fontsize=7.7,
            color=colour,
            zorder=6,
            bbox=dict(facecolor="white", edgecolor="none", pad=0.7, alpha=0.94),
        )


def add_panel(ax, y, height, colour, title):
    panel = FancyBboxPatch(
        (0.015, y),
        0.97,
        height,
        boxstyle="round,pad=0.008,rounding_size=0.008",
        linewidth=0,
        facecolor=colour,
        zorder=0,
    )
    ax.add_patch(panel)
    ax.text(
        0.026,
        y + height - 0.024,
        title,
        ha="left",
        va="top",
        fontsize=10.7,
        color=INK,
        fontweight="bold",
        zorder=2,
    )


def build_figure():
    fig, ax = plt.subplots(figsize=(16, 10), dpi=180)
    fig.patch.set_facecolor("white")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(
        0.5,
        0.976,
        "Geometry-coupled feedforward–feedback control with explicit observation contracts",
        ha="center",
        va="top",
        fontsize=19,
        fontweight="bold",
        color="#111111",
    )
    ax.text(
        0.5,
        0.945,
        "Cell-cycle reference, measured morphology and latent-state feedback jointly shape actuator authority.",
        ha="center",
        va="top",
        fontsize=10.5,
        color=GREY,
    )

    add_panel(ax, 0.705, 0.215, PANEL_GREEN, "PROGRAMMED REFERENCE AND CONTROLLER")
    add_panel(ax, 0.365, 0.315, PANEL_BLUE, "BIOPHYSICAL PLANT")
    add_panel(ax, 0.075, 0.265, PANEL_ORANGE, "INPUTS, LATENT STATES AND OBSERVATION MODEL")

    # Top layer: reference, energetic controller, actuator.
    reference = add_box(
        ax,
        (0.045, 0.720),
        0.205,
        0.125,
        title="Cell-cycle reference",
        lines=(
            r"$G_{\rm sp}(t),\ R(t),\ D(t)$",
            "programmed reference / feedforward",
        ),
        edge=GREEN,
        face=GREEN_FILL,
        title_size=10.6,
        body_size=8.7,
    )
    controller = add_box(
        ax,
        (0.300, 0.715),
        0.270,
        0.158,
        title="Energetic feedback controller",
        lines=(
            r"$e_G=G_{\rm sp}-\widehat{G}$",
            r"$P_{\rm sp}=P_0+a_RR+K_Ge_G$",
            r"$e_P=(P_{\rm sp}-\widehat{P})/P_0$",
            r"$u_{\rm raw}=u_{\rm ff}+a_RR+K_Pe_P$",
        ),
        edge=GREEN,
        face=GREEN_FILL,
        body_size=8.6,
        title_y=0.84,
    )
    actuator = add_box(
        ax,
        (0.625, 0.720),
        0.320,
        0.130,
        title="Pump actuator with selective override",
        lines=(
            r"$u_{\rm eff}=(1-k_WW)\,\operatorname{clip}(u_{\rm raw})$",
            r"$W$ modulates pump authority; $u_K$ schedules controller gains",
        ),
        edge=ORANGE,
        face=ORANGE_FILL,
        body_size=9.2,
    )
    add_arrow(ax, (0.250, 0.782), (0.300, 0.782), colour=GREEN)
    add_arrow(ax, (0.570, 0.785), (0.625, 0.785), colour=ORANGE)

    # Middle layer: morphology observation hierarchy, plant, readouts.
    morphology = add_box(
        ax,
        (0.045, 0.390),
        0.275,
        0.220,
        title="Morphology state and observation hierarchy",
        lines=(
            r"$\mathbf{g}(t)=[L_{\rm branch},J_{\rm density},F_{\rm form},\ldots]^{\mathsf{T}}$",
            "primary confirmatory endpoint",
            r"$G_{\rm obs}=q(\mathbf{g})$: optional frozen scalar proxy",
            r"$G$: reduced model morphology state",
            r"$a(G),v(G),c(G),\ell(G)$: model geometry maps",
            "one scalar does not identify four maps",
        ),
        edge=GREEN,
        face=GREEN_FILL,
        title_size=10.1,
        body_size=8.0,
        title_y=0.88,
    )
    plant = add_box(
        ax,
        (0.365, 0.385),
        0.355,
        0.225,
        title="Shared protonic-flux plant",
        lines=(
            r"$J_H=J_{\rm pump}(u_{\rm eff},u_R,a)-J_{\rm ATP}-J_{\rm leak}(u_L,\ell)$",
            r"$\dot{V}=J_H-J_{\rm ion}$",
            r"$\dot{\Delta{\rm pH}}=\{\eta_H[a(G)/v(G)]J_H-k_{H{\rm ex}}H\}/\gamma_T$",
            r"$\mathbf{x}=[V,\Delta{\rm pH},G,\rho,W]^{\mathsf{T}}$",
        ),
        edge=BLUE,
        face=BLUE_FILL,
        title_size=10.5,
        body_size=8.4,
        title_y=0.87,
    )
    readouts = add_box(
        ax,
        (0.765, 0.385),
        0.190,
        0.225,
        title="Measured and derived readouts",
        lines=(
            r"$V=-\Delta\psi$; physical $\Delta{\rm pH}$",
            r"$H=\gamma_T\Delta{\rm pH}$; $P=V+H$",
            r"$\eta_P=P/P_{\rm sp}$ (control)",
            r"$\chi_H=H/P$ (bounded)",
            r"$h=\Delta p/\Delta\psi=P/V$",
            "$h$: descriptive PMF/voltage ratio; not power",
        ),
        edge=BLUE,
        face=BLUE_FILL,
        title_size=9.7,
        body_size=7.9,
        title_y=0.90,
    )
    add_arrow(
        ax,
        (0.320, 0.498),
        (0.365, 0.498),
        colour=GREEN,
        label="physical coupling",
        label_offset=(0, 0.022),
    )
    add_arrow(ax, (0.720, 0.498), (0.765, 0.498), colour=BLUE)
    add_arrow(
        ax,
        (0.680, 0.720),
        (0.680, 0.610),
        colour=ORANGE,
        label=r"$u_{\rm eff}$",
        label_offset=(0.028, 0),
    )
    # Reference-to-morphology feedforward and observation feedback.
    add_arrow(
        ax,
        (0.148, 0.720),
        (0.148, 0.610),
        colour=GREEN,
        label=r"$G_{\rm sp}\rightarrow G_\infty$",
        label_offset=(0.056, 0),
    )
    add_poly_arrow(
        ax,
        [(0.250, 0.610), (0.340, 0.650), (0.340, 0.715)],
        colour=GREEN,
        label=r"$\widehat{G}=G_{\rm obs}=q(\mathbf{g})$",
        label_xy=(0.292, 0.650),
    )
    add_poly_arrow(
        ax,
        [(0.860, 0.610), (0.860, 0.682), (0.520, 0.682), (0.520, 0.715)],
        colour=BLUE,
        label=r"$\widehat{P}$",
        label_xy=(0.745, 0.682),
    )

    # Bottom layer: decomposed inputs, latent states, observation/calibration contract.
    inputs = add_box(
        ax,
        (0.035, 0.090),
        0.300,
        0.190,
        title="Five imposed input axes",
        lines=(
            r"$u_R$: respiratory-capacity loss   |   $u_L$: proton leak",
            r"$u_D$: current exposure / proximal target engagement",
            r"$u_S$: selector bias   |   $u_K$: gain schedule",
            r"$u_R=u_L=u_D=u_S=u_K=\sigma$ only on the composite diagonal",
            r"$A_D(t)=\int_0^t E_D(\tau)\,d\tau$: protocol covariate, not an input",
        ),
        edge=RED,
        face=RED_FILL,
        title_size=10.4,
        body_size=7.8,
        title_y=0.88,
    )
    latent = add_box(
        ax,
        (0.380, 0.085),
        0.280,
        0.200,
        title="Latent selector dynamics",
        lines=(
            r"$\dot{W}=f_W(\widehat{\rho},d_G,d_P,u_S,W)$",
            r"$\dot{\rho}=f_\rho(P,D_c,u_D,\rho)$",
            r"$W$: actuator-authority / selector state",
            r"$\rho$: latent slow-impairment state",
            r"$W,\rho$ are model-defined scales—not direct biomarkers",
        ),
        edge=ORANGE,
        face=ORANGE_FILL,
        title_size=10.2,
        body_size=8.0,
        title_y=0.87,
    )
    observation = add_box(
        ax,
        (0.705, 0.085),
        0.255,
        0.200,
        title="Experimental observation contract",
        lines=(
            r"$\mathbf{y}(t)=[V_{\rm cal},\Delta{\rm pH}_{\rm cal},\mathbf{g},E_D]^{\mathsf{T}}$",
            r"$\widehat{W},\widehat{\rho}$: state-space inference",
            "predeclared sign / scale anchors",
            "held-out predictive validation",
            "causal W claim: perturbation + engagement + rescue",
        ),
        edge=GREY,
        face=GREY_FILL,
        title_size=9.7,
        body_size=7.8,
        title_y=0.88,
    )
    add_arrow(
        ax,
        (0.335, 0.185),
        (0.380, 0.185),
        colour=RED,
        label=r"$u_D,u_S$",
        label_offset=(0, 0.025),
    )
    add_poly_arrow(
        ax,
        [(0.610, 0.285), (0.742, 0.340), (0.742, 0.690), (0.742, 0.720)],
        colour=ORANGE,
        label=r"$W$ selective override",
        label_xy=(0.742, 0.352),
    )
    add_poly_arrow(
        ax,
        [(0.430, 0.285), (0.342, 0.340), (0.342, 0.690), (0.430, 0.690), (0.430, 0.715)],
        colour=ORANGE,
        label=r"$\widehat{\rho}$",
        label_xy=(0.342, 0.352),
    )
    add_arrow(
        ax,
        (0.832, 0.385),
        (0.832, 0.285),
        colour=BLUE,
        label="observations",
        label_offset=(0.052, 0),
    )
    add_arrow(
        ax,
        (0.705, 0.185),
        (0.660, 0.185),
        colour=GREY,
        label="estimates",
        label_offset=(0, 0.023),
    )
    add_poly_arrow(
        ax,
        [(0.335, 0.240), (0.352, 0.320), (0.352, 0.365), (0.410, 0.385)],
        colour=RED,
        label=r"$u_R,u_L$",
        label_xy=(0.352, 0.332),
        linestyle="--",
    )

    ax.text(
        0.5,
        0.045,
        "Solid boxes distinguish imposed inputs, measured observables, latent states, and derived readouts. "
        "Only the decomposed axes have intervention-specific interpretations.",
        ha="center",
        va="center",
        fontsize=9.2,
        color=GREY,
    )
    return fig


def main():
    if REFERENCE.exists() and not ARCHIVE.exists():
        ARCHIVE.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REFERENCE, ARCHIVE)

    fig = build_figure()
    for output in OUTPUTS:
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(
            output,
            dpi=220,
            bbox_inches="tight",
            facecolor="white",
            metadata={
                "Title": "Corrected Figure 2 control architecture",
                "Description": (
                    "Explicit five-input, latent-state, morphology-observation, "
                    "and energetic-readout contracts."
                ),
            },
        )
    PLOS_TIFF.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        PLOS_TIFF,
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(fig)
    if not FIG1_REFERENCE.exists():
        raise FileNotFoundError(FIG1_REFERENCE)
    for output in FIG1_OUTPUTS:
        output.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(FIG1_REFERENCE, output)
    print("Archived previous reference:", ARCHIVE)
    for output in OUTPUTS:
        print("Wrote:", output)
    print("Wrote:", PLOS_TIFF)
    return {
        "Fig1": str(FIG1_OUTPUTS[0]),
        "Fig2": str(OUTPUTS[1]),
    }


if __name__ == "__main__":
    main()
