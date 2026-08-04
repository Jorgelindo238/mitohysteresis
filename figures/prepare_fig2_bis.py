"""Compatibility entry point for preparing the current Figure 2 reference.

The historical geometry-based renderer remains below solely to preserve the
development record. Executing this module now delegates to the canonical
minimal-electrochemical renderer and distributor, so it cannot overwrite the
manuscript with the superseded architecture.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


ROOT = Path(__file__).resolve().parents[1]
SUPPLIED_SOURCE = ROOT / "figures" / "source" / "Fig2_bis_bis_supplied.png"
REFERENCE = ROOT / "figures" / "reference" / "Fig2_reference.png"
FIG2_OUTPUTS = (
    ROOT / "figures" / "fig02_control_architecture_revised.png",
    ROOT / "manuscript" / "figures" / "fig02_control_architecture_revised.png",
    ROOT / "manuscript" / "plos_figures" / "Fig2.png",
)
FIG1_REFERENCE = ROOT / "figures" / "reference" / "Fig1_reference.png"
FIG1_OUTPUTS = (
    ROOT / "figures" / "fig01_mitocycle_revised.png",
    ROOT / "manuscript" / "figures" / "fig01_mitocycle_revised.png",
    ROOT / "manuscript" / "plos_figures" / "Fig1.png",
)

GREEN = "#0B6B2B"
BLUE = "#0B4F9C"
ORANGE = "#D94B00"
RED = "#C91C16"
GRAY = "#4E5968"


def _cover(ax, x: float, y: float, width: float, height: float, color: str) -> None:
    ax.add_patch(
        Rectangle(
            (x, y),
            width,
            height,
            facecolor=color,
            edgecolor="none",
            zorder=3,
        )
    )


def _label(
    ax,
    x: float,
    y: float,
    text: str,
    *,
    size: float = 13,
    color: str = "#111111",
    weight: str = "normal",
    ha: str = "center",
) -> None:
    ax.text(
        x,
        y,
        text,
        fontsize=size,
        color=color,
        fontfamily="DejaVu Sans",
        fontweight=weight,
        ha=ha,
        va="center",
        zorder=4,
    )


def build_figure() -> plt.Figure:
    if not SUPPLIED_SOURCE.exists():
        raise FileNotFoundError(SUPPLIED_SOURCE)
    image = plt.imread(SUPPLIED_SOURCE)
    height, width = image.shape[:2]
    fig = plt.figure(figsize=(width / 100, height / 100), dpi=100)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.imshow(image, extent=(0, width, height, 0), interpolation="nearest")
    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)
    ax.axis("off")

    # Cell-cycle reference.
    _cover(ax, 77, 169, 320, 78, "#FBFDFB")
    _label(ax, 237, 187, r"$G_{sp}(t),\ R_c(t),\ D_c(t),\ F_c(t)$", size=14)
    _label(ax, 237, 226, "programmed references / feedforward", size=12.5)

    # Energetic feedback controller.
    _cover(ax, 520, 145, 425, 112, "#FBFDFB")
    _label(ax, 733, 177, r"$e_G=G_{sp}-\hat{G}$", size=13)
    _label(
        ax,
        733,
        201,
        r"$P_{sp}=\mathrm{clip}[P_0+a_R(R_c-0.70)+K_Ge_G,\ P_{\min},P_{\max}]$",
        size=11.5,
    )
    _label(ax, 733, 225, r"$e_P=(P_{sp}-\hat{P})/P_0$", size=13)
    _label(
        ax,
        733,
        249,
        r"$u_{pre}=u_{ff}+a_uR_c+K_Pe_P,\quad u_{raw}=\mathrm{clip}(u_{pre},0,1)$",
        size=11.5,
    )

    # Pump actuator.
    _cover(ax, 1058, 164, 432, 87, "#FFFBF7")
    _label(
        ax,
        1274,
        188,
        r"$u_{\mathrm{eff}}=u_{\mathrm{raw}}(1-k_WW)$",
        size=14,
    )
    _label(
        ax,
        1274,
        226,
        r"$W$ modulates pump authority; $u_K$ schedules gain",
        size=10.2,
    )
    # Remove a rasterized remnant from the supplied controller equation that
    # extended beyond its box.
    # Correct the two observer/reference arrow labels.
    _cover(ax, 250, 288, 145, 42, "#F8FCF8")
    _label(ax, 322, 309, r"$G_{sp}\rightarrow G_\infty$", size=12, color=GREEN)
    _cover(ax, 395, 306, 230, 46, "#F7FBF8")
    _label(ax, 510, 329, r"$\hat{G}=G$ (ideal observer)", size=11.5, color=GREEN)

    # Morphology hierarchy.
    _cover(ax, 60, 405, 425, 187, "#FCFEFC")
    _label(
        ax,
        273,
        428,
        r"$\mathbf{g}(t)=[f_V,M_0,N_{\rm obj},f_{\rm conn},L_{\rm branch},d_{\rm junction},\ldots]^{\mathrm{T}}$",
        size=10.7,
    )
    _label(ax, 273, 457, "primary preregistered 3D morphology endpoint", size=12)
    _label(
        ax,
        273,
        486,
        r"$G_{\mathrm{obs}}=f_G(\mathbf{g}(t))$: optional frozen scalar proxy",
        size=11.7,
    )
    _label(ax, 273, 515, r"$G$: reduced model morphology state", size=12)
    _label(
        ax,
        273,
        545,
        r"$a(G),\,v(G),\,c(G),\,\ell(G)$: model geometry maps",
        size=12,
    )
    _label(ax, 273, 575, "one scalar cannot identify four maps", size=12)

    # Shared protonic-flux plant.
    _cover(ax, 598, 403, 482, 188, "#FCFDFF")
    _label(
        ax,
        839,
        429,
        r"$j_H=j_{\mathrm{pump}}-j_{\mathrm{ATP}}-j_{\mathrm{leak}}$",
        size=14,
    )
    _label(
        ax,
        839,
        462,
        r"$j_{\mathrm{pump}}=J_{\mathrm{pump}}^{\max}c(G)q(\rho,u_R)u_{\mathrm{eff}}b_P(P)$",
        size=12.5,
    )
    _label(ax, 839, 496, r"$\dot V=j_H-j_{\mathrm{ion}}$", size=14)
    _label(
        ax,
        839,
        531,
        r"$\dot{\Delta pH}=\{\eta_H[a(G)/v(G)]j_H-k_{Hex}(\gamma_T\Delta pH-H_{env})\}/\gamma_T$",
        size=11.7,
    )
    _label(
        ax,
        839,
        568,
        r"$\mathbf{x}=[V,\Delta pH,G,\rho,W]^{\mathrm{T}}$",
        size=14,
        weight="bold",
    )

    # Measured and derived readouts.
    _cover(ax, 1190, 397, 310, 194, "#FCFDFF")
    _label(
        ax,
        1345,
        412,
        r"$V=-\Delta\psi$: electrical magnitude",
        size=10.5,
    )
    _label(
        ax,
        1345,
        438,
        r"$\Delta pH$: physical pH difference",
        size=10.5,
    )
    _label(ax, 1345, 465, r"$H=\gamma_T\Delta pH,\quad P=V+H$", size=11.5)
    _label(
        ax,
        1345,
        492,
        r"$\eta_P=\hat{P}/(P_{sp}+\varepsilon_V)$ (control)",
        size=10.2,
    )
    _label(
        ax,
        1345,
        519,
        r"$\chi_H=H/(P+\varepsilon_V)$ (bounded)",
        size=10.2,
    )
    _label(ax, 1345, 546, r"$h=P/(V+\varepsilon_V)$", size=11)
    _label(
        ax,
        1345,
        574,
        r"$h$: descriptive PMF/voltage ratio; not power",
        size=9.7,
    )

    # Five imposed input axes.
    _cover(ax, 48, 718, 440, 184, "#FFFCFB")
    _label(
        ax,
        268,
        739,
        r"$u_R$: respiratory-capacity loss   |   $u_L$: proton leak",
        size=11.8,
    )
    _label(
        ax,
        268,
        769,
        r"$u_D$: current exposure / proximal target engagement",
        size=11.8,
    )
    _label(
        ax,
        268,
        799,
        r"$u_S$: selector bias   |   $u_K$: gain schedule",
        size=11.8,
    )
    _label(
        ax,
        268,
        837,
        r"$u_R=u_L=u_D=u_S=u_K=\sigma$ only on the composite diagonal",
        size=11.2,
    )
    _label(
        ax,
        268,
        880,
        r"$A_D(t)=\int_0^t E_D(\tau)\,d\tau$: protocol covariate, not an input",
        size=11.2,
    )

    # Latent selector and impairment dynamics.
    _cover(ax, 586, 707, 426, 199, "#FFFCFA")
    _label(
        ax,
        799,
        727,
        r"$d_P=\mathrm{clip}(1-\eta_P),\quad d_G=\mathrm{clip}(G_{sp}-\hat{G})$",
        size=10,
    )
    _label(
        ax,
        799,
        752,
        r"$\tau_W\dot W=\mathcal{S}[(\beta_Su_S+\alpha_\rho\hat{\rho}+\alpha_Gd_G+\alpha_Pd_P+\alpha_WW-\theta_W)/w_W]-W$",
        size=7.8,
    )
    _label(
        ax,
        799,
        780,
        r"$\rho_\infty=\mathrm{clip}[\rho_0+\beta_Du_D+k_{\rho P}d_P+k_{\rho D}D_c]$",
        size=9.1,
    )
    _label(ax, 799, 805, r"$\tau_\rho\dot\rho=\rho_\infty-\rho$", size=10.5)
    _label(
        ax,
        799,
        835,
        r"$W$: actuator-authority / selector state",
        size=10.2,
    )
    _label(
        ax,
        799,
        865,
        r"$\rho$: latent slow-impairment state",
        size=10.2,
    )
    _label(
        ax,
        799,
        894,
        r"$W,\rho$ are model-defined scales—not direct biomarkers",
        size=10.1,
    )

    # Experimental observation contract.
    _cover(ax, 1108, 724, 403, 185, "#FCFCFC")
    _label(
        ax,
        1310,
        745,
        r"$\mathbf{y}_{\mathrm{obs}}(t)=[V_{\mathrm{cal}},\Delta pH_{\mathrm{cal}},\mathbf{g}(t)]^{\mathrm{T}}$",
        size=10.2,
        weight="bold",
    )
    _label(
        ax,
        1310,
        776,
        r"$E_D(t)$: recorded imposed exposure",
        size=10.3,
    )
    _label(
        ax,
        1310,
        807,
        r"$A_D$: protocol covariate, not an input",
        size=10.3,
    )
    _label(
        ax,
        1310,
        838,
        r"$W,\rho$: state-space inference with sign / scale anchors",
        size=9.7,
    )
    _label(ax, 1310, 870, "held-out predictive validation", size=10.5)
    _label(
        ax,
        1310,
        899,
        r"causal $W$ claim: perturbation + engagement + rescue",
        size=9.8,
    )

    # Correct the two input-arrow labels outside the boxes.
    _cover(ax, 510, 623, 90, 40, "#FBFCFC")
    _label(ax, 555, 644, r"$u_R,u_L$", size=11, color=RED)
    _cover(ax, 498, 737, 75, 65, "#FFFCFA")
    _label(ax, 535, 758, r"$u_D,u_S$", size=11, color=RED)
    _cover(ax, 493, 426, 105, 48, "#F7FAFC")
    _label(ax, 545, 456, "physical coupling", size=9.7, color=GREEN)

    return fig


def main() -> dict[str, str]:
    from generate_electrochemical_replan import figure2_proposal
    from prepare_minimal_reference_figures import main as prepare_current_references

    figure2_proposal()
    return prepare_current_references()


if __name__ == "__main__":
    main()
