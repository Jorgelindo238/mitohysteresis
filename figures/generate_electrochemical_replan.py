"""Generate deterministic planning and draft figures for the minimal model."""

from __future__ import annotations

import csv
import json
import shutil
import sys
from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Patch, Rectangle
from matplotlib.lines import Line2D
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.electrochemical_hysteresis import (  # noqa: E402
    ElectrochemicalParameters,
    PHASE_NAMES,
    simulate_cycle,
    sweep_hysteresis,
)
from analysis.electrochemical_model_discrimination import (  # noqa: E402
    ControllerSettings,
    simulate_competitor,
)


OUT = ROOT / "figures" / "electrochemical_replan"
FIG1 = ROOT / "figures" / "reference" / "Fig1_reference.png"
PLOS_OUT = ROOT / "manuscript" / "plos_figures"

GREEN = "#176B3A"
GREEN_LIGHT = "#EAF4EC"
BLUE = "#1557A0"
BLUE_LIGHT = "#EDF4FD"
ORANGE = "#D95F0E"
ORANGE_LIGHT = "#FFF2E9"
RED = "#B3261E"
RED_LIGHT = "#FCEDEC"
PURPLE = "#6A3D9A"
INK = "#17212B"
MUTED = "#52606D"
GRAY_LIGHT = "#F5F7F8"
GRAY = "#9AA5B1"
PHASE_COLORS = ("#176B3A", "#238C7E", "#D9901A", "#C6532D")
PHASE_SHADES = ("#EAF4EC", "#E8F5F3", "#FFF5DF", "#FCECE6")
PHASE_BOUNDS = (0.0, 0.25, 0.40, 0.80, 1.0)

# Keep all plotted baseline and perturbation cycles aligned with the numerical
# validation artifact cited in the manuscript.
VALIDATION_CYCLES = 16
VALIDATION_STEPS_PER_CYCLE = 4000


def _box(
    ax: plt.Axes,
    xy: tuple[float, float],
    width: float,
    height: float,
    *,
    face: str,
    edge: str,
    radius: float = 0.018,
    linewidth: float = 1.8,
    zorder: int = 1,
) -> FancyBboxPatch:
    patch = FancyBboxPatch(
        xy,
        width,
        height,
        boxstyle=f"round,pad=0.012,rounding_size={radius}",
        transform=ax.transAxes,
        facecolor=face,
        edgecolor=edge,
        linewidth=linewidth,
        zorder=zorder,
    )
    ax.add_patch(patch)
    return patch


def _arrow(
    ax: plt.Axes,
    start: tuple[float, float],
    end: tuple[float, float],
    *,
    color: str = INK,
    width: float = 1.8,
    style: str = "-|>",
    mutation: float = 15,
    connection: str = "arc3",
) -> None:
    ax.add_patch(
        FancyArrowPatch(
            start,
            end,
            transform=ax.transAxes,
            arrowstyle=style,
            mutation_scale=mutation,
            linewidth=width,
            color=color,
            connectionstyle=connection,
            zorder=3,
        )
    )


def _text(
    ax: plt.Axes,
    x: float,
    y: float,
    text: str,
    *,
    size: float = 11,
    color: str = INK,
    weight: str = "normal",
    ha: str = "center",
    va: str = "center",
    linespacing: float = 1.25,
    zorder: int = 4,
) -> None:
    ax.text(
        x,
        y,
        text,
        transform=ax.transAxes,
        fontsize=size,
        color=color,
        fontweight=weight,
        ha=ha,
        va=va,
        linespacing=linespacing,
        family="DejaVu Sans",
        zorder=zorder,
    )


def _save(fig: plt.Figure, name: str) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name
    fig.savefig(path, dpi=180, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {path}")
    return path


def _add_phase_context(axis: plt.Axes, *, show_labels: bool = False) -> None:
    """Add the imposed phase intervals without implying fitted phase data."""

    for index, phase in enumerate(PHASE_NAMES):
        start = PHASE_BOUNDS[index]
        end = PHASE_BOUNDS[index + 1]
        axis.axvspan(
            start,
            end,
            color=PHASE_SHADES[index],
            alpha=0.38,
            linewidth=0,
            zorder=0,
        )
        axis.axvline(start, color="#D2D8DD", lw=0.8, zorder=1)
        if show_labels:
            axis.text(
                0.5 * (start + end),
                1.04,
                phase,
                ha="center",
                va="bottom",
                transform=axis.get_xaxis_transform(),
                color=PHASE_COLORS[index],
                fontweight="bold",
                fontsize=10.5,
            )
    axis.axvline(1.0, color="#D2D8DD", lw=0.8, zorder=1)


def _panel_label(axis: plt.Axes, label: str) -> None:
    axis.text(
        -0.055,
        1.02,
        label,
        transform=axis.transAxes,
        fontsize=12,
        fontweight="bold",
        ha="left",
        va="bottom",
        color=INK,
        clip_on=False,
    )


def planning_figure() -> Path:
    fig, ax = plt.subplots(figsize=(16, 9))
    ax.set_axis_off()
    _text(
        ax,
        0.5,
        0.955,
        "Replanning the manuscript around a minimal mitochondrial electrochemical plant",
        size=22,
        weight="bold",
    )
    _text(
        ax,
        0.5,
        0.915,
        "Preserve the cell-cycle observation; replace geometry inference with charge–discharge control and explicit claim boundaries",
        size=11.5,
        color=MUTED,
    )

    columns = (
        (0.025, 0.17, 0.285, 0.69, GREEN_LIGHT, GREEN, "1  RETAIN"),
        (0.357, 0.17, 0.286, 0.69, BLUE_LIGHT, BLUE, "2  REDUCE"),
        (0.690, 0.17, 0.285, 0.69, ORANGE_LIGHT, ORANGE, "3  REBUILD"),
    )
    for x, y, w, h, face, edge, heading in columns:
        _box(ax, (x, y), w, h, face=face, edge=edge, radius=0.025, linewidth=2.2)
        _text(ax, x + 0.025, y + h - 0.045, heading, size=14, color=edge, weight="bold", ha="left")

    if FIG1.exists():
        image = mpimg.imread(FIG1)
        inset = fig.add_axes((0.055, 0.515, 0.225, 0.245), zorder=2)
        inset.imshow(image)
        inset.set_axis_off()
        for spine in inset.spines.values():
            spine.set_visible(True)
            spine.set_color(GREEN)
            spine.set_linewidth(1.2)
    _text(
        ax,
        0.167,
        0.455,
        "Figure 1 remains the biological reference",
        size=13,
        weight="bold",
        color=GREEN,
    )
    _text(
        ax,
        0.167,
        0.355,
        "Cell-cycle program\nG1 → G1/S → S/G2 → M\n\nFusion / hyperfusion / fission / partitioning\nis retained as an observed phase-associated schedule.",
        size=11.2,
    )
    _text(
        ax,
        0.167,
        0.225,
        "No universal morphology law is claimed.",
        size=10.5,
        color=MUTED,
        weight="bold",
    )

    centre_x = 0.50
    modules = (
        (0.388, 0.702, 0.224, 0.090, GREEN_LIGHT, GREEN, "Cell-cycle input  $c(t)$\nfusion–fission schedule"),
        (0.388, 0.555, 0.224, 0.105, ORANGE_LIGHT, ORANGE, "Two-threshold controller\n$\\Delta p_{on}<\\Delta p_{off}$"),
        (0.388, 0.365, 0.224, 0.145, BLUE_LIGHT, BLUE, "Electrochemical plant\n$\\tau_\\Psi,\\ \\tau_H,\\ g_L,\\ g_{ATP}$\n$j_{pump}-j_{ATP}-j_{leak}$"),
        (0.388, 0.225, 0.224, 0.090, GRAY_LIGHT, MUTED, "Outputs\n$\\Delta\\Psi_m,\\ \\Delta pH,\\ \\Delta p$"),
    )
    for x, y, w, h, face, edge, label in modules:
        _box(ax, (x, y), w, h, face=face, edge=edge, radius=0.014, linewidth=1.7)
        _text(ax, x + w / 2, y + h / 2, label, size=11.5, weight="bold" if y > 0.35 else "normal")
    for start_y, end_y in ((0.702, 0.660), (0.555, 0.510), (0.365, 0.315)):
        _arrow(ax, (centre_x, start_y), (centre_x, end_y), color=INK, width=1.5)
    _arrow(ax, (0.612, 0.410), (0.635, 0.610), color=ORANGE, width=1.5, connection="arc3,rad=-0.2")
    _text(ax, 0.650, 0.486, "feedback", size=9.2, color=ORANGE, ha="left")

    rebuilt = (
        ("Figure 2", "minimal circuit\nand observation contract"),
        ("Figure 3", "cell-cycle charge–discharge\ntrajectories"),
        ("Figure 4", "hysteresis loop\nand switching thresholds"),
        ("Figure 5", "stability, robustness\nand identifiability"),
        ("Figure 6", "perturbation and rescue\npredictions"),
    )
    y = 0.733
    for number, label in rebuilt:
        _box(ax, (0.716, y - 0.047), 0.232, 0.077, face="white", edge=ORANGE, radius=0.010, linewidth=1.25)
        _text(ax, 0.741, y - 0.009, number, size=10.5, color=ORANGE, weight="bold", ha="left")
        _text(ax, 0.822, y - 0.009, label, size=9.4, ha="left")
        y -= 0.105
    _box(ax, (0.716, 0.182), 0.232, 0.070, face=GRAY_LIGHT, edge=MUTED, radius=0.010, linewidth=1.2)
    _text(
        ax,
        0.832,
        0.217,
        "Differentiation: future hypothesis only\nno present-model demonstration",
        size=9.5,
        color=MUTED,
        weight="bold",
    )

    _arrow(ax, (0.315, 0.515), (0.350, 0.515), color=INK, width=2.2, mutation=19)
    _arrow(ax, (0.648, 0.515), (0.683, 0.515), color=INK, width=2.2, mutation=19)

    _box(ax, (0.025, 0.055), 0.950, 0.075, face=RED_LIGHT, edge=RED, radius=0.012, linewidth=1.4)
    _text(
        ax,
        0.5,
        0.093,
        "Removed from the core plant: geometry maps, morphology state $G$, selector $W$, impairment $\\rho$,\nand composite stress diagonal $\\sigma$",
        size=10.2,
        color=RED,
        weight="bold",
    )
    return _save(fig, "replanning_electrochemical_model.png")


def _draw_capacitor(ax: plt.Axes, x: float, y_top: float, y_bottom: float, label: str) -> None:
    midpoint = 0.5 * (y_top + y_bottom)
    upper_plate = midpoint + 0.014
    lower_plate = midpoint - 0.014
    ax.plot([x, x], [y_top, upper_plate], transform=ax.transAxes, color=BLUE, lw=2)
    ax.plot(
        [x - 0.020, x + 0.020],
        [upper_plate, upper_plate],
        transform=ax.transAxes,
        color=BLUE,
        lw=3,
    )
    ax.plot(
        [x - 0.020, x + 0.020],
        [lower_plate, lower_plate],
        transform=ax.transAxes,
        color=BLUE,
        lw=3,
    )
    ax.plot([x, x], [lower_plate, y_bottom], transform=ax.transAxes, color=BLUE, lw=2)
    _text(ax, x + 0.038, midpoint, label, size=10.1, color=BLUE, ha="left")


def _draw_resistor(
    ax: plt.Axes,
    x: float,
    y_top: float,
    y_bottom: float,
    label: str,
    color: str,
) -> None:
    midpoint = 0.5 * (y_top + y_bottom)
    resistor_top = y_top - 0.025
    resistor_bottom = y_bottom + 0.025
    ys = np.linspace(resistor_top, resistor_bottom, 9)
    xs = np.array([0, -1, 1, -1, 1, -1, 1, -1, 0], dtype=float) * 0.012 + x
    ax.plot([x, x], [y_top, resistor_top], transform=ax.transAxes, color=color, lw=2)
    ax.plot(xs, ys, transform=ax.transAxes, color=color, lw=2)
    ax.plot([x, x], [resistor_bottom, y_bottom], transform=ax.transAxes, color=color, lw=2)
    _text(ax, x + 0.028, midpoint, label, size=10.3, color=color, ha="left")


def figure2_proposal() -> Path:
    fig, ax = plt.subplots(figsize=(16, 9))
    ax.set_axis_off()

    # The supplied reworked Figure 2 is the visual reference.  The arrows below
    # make the implemented causal architecture explicit: prescribed factors and
    # relay command enter the plant, plant states enter the observation block,
    # and derived PMF closes the feedback loop.
    _box(
        ax,
        (0.018, 0.700),
        0.285,
        0.270,
        face=GREEN_LIGHT,
        edge=GREEN,
        radius=0.020,
        linewidth=2.0,
    )
    _text(ax, 0.160, 0.925, "CELL-CYCLE PROGRAM", size=14, color=GREEN, weight="bold")
    _text(ax, 0.160, 0.858, "$c(t):$  G1 → G1/S → S/G2 → M", size=12)
    _text(
        ax,
        0.160,
        0.803,
        "fusion-biased → hyperfusion → fission → partitioning",
        size=10.2,
    )
    _text(
        ax,
        0.160,
        0.748,
        "$s_c(t)$: prescribed ETC-source-gain factor",
        size=9.7,
        color=GREEN,
    )
    _text(
        ax,
        0.160,
        0.713,
        "$D_c(t)$: prescribed ATP-linked proton-return-load factor",
        size=9.3,
        color=GREEN,
    )

    _box(
        ax,
        (0.345, 0.700),
        0.290,
        0.270,
        face=ORANGE_LIGHT,
        edge=ORANGE,
        radius=0.020,
        linewidth=2.0,
    )
    _text(ax, 0.490, 0.925, "HYSTERETIC CONTROLLER", size=14, color=ORANGE, weight="bold")
    _text(
        ax,
        0.490,
        0.865,
        "$q\\in\\{0,1\\}$ commands the regulated ETC term;\n"
        "fixed $b_0=0.05$: normalized residual-source term",
        size=9.7,
        linespacing=1.08,
    )
    _text(ax, 0.490, 0.795, "$q^{+}=1$ if $q=0$ and $\\Delta p\\leq p_{on}$", size=10.6)
    _text(ax, 0.490, 0.750, "$q^{+}=0$ if $q=1$ and $\\Delta p\\geq p_{off}$", size=10.6)
    _text(ax, 0.490, 0.715, "$q^{+}=q$ otherwise", size=9.8, color=MUTED)

    _box(
        ax,
        (0.682, 0.700),
        0.300,
        0.270,
        face=GRAY_LIGHT,
        edge=MUTED,
        radius=0.020,
        linewidth=2.0,
    )
    _text(
        ax,
        0.832,
        0.925,
        "OBSERVABLES AND DERIVED PMF",
        size=13.2,
        color=MUTED,
        weight="bold",
    )
    _text(ax, 0.832, 0.858, "$\\Delta\\Psi_m$: positive potential magnitude", size=10.7)
    _text(
        ax,
        0.832,
        0.808,
        "$\\Delta pH$: matrix-minus-IMS pH difference",
        size=9.8,
    )
    _text(ax, 0.832, 0.755, "$\\Delta p$: derived inward PMF magnitude", size=10.5)

    _box(
        ax,
        (0.040, 0.270),
        0.920,
        0.350,
        face=BLUE_LIGHT,
        edge=BLUE,
        radius=0.025,
        linewidth=2.2,
    )
    _text(
        ax,
        0.500,
        0.575,
        "REDUCED INNER MEMBRANE ELECTROCHEMICAL MODEL",
        size=15,
        color=BLUE,
        weight="bold",
    )

    # Explicit input, state-output, and feedback paths.
    _arrow(ax, (0.160, 0.700), (0.160, 0.625), color=GREEN, width=2.1)
    _text(ax, 0.125, 0.661, "$s_c,\\ D_c$", size=9.6, color=GREEN)
    _arrow(ax, (0.490, 0.700), (0.490, 0.625), color=ORANGE, width=2.1)
    _text(ax, 0.512, 0.661, "$q$", size=10, color=ORANGE)
    _arrow(ax, (0.835, 0.625), (0.835, 0.700), color=BLUE, width=2.1)
    _text(ax, 0.900, 0.661, "$\\Delta\\Psi_m,\\ \\Delta pH$", size=9.5, color=BLUE)
    _arrow(
        ax,
        (0.735, 0.700),
        (0.600, 0.700),
        color=ORANGE,
        width=1.7,
        connection="arc3,rad=-0.27",
    )
    _text(ax, 0.670, 0.678, "$\\Delta p$ feedback", size=9.7, color=ORANGE)

    y_top, y_bottom = 0.500, 0.345
    ax.plot([0.120, 0.835], [y_top, y_top], transform=ax.transAxes, color=BLUE, lw=2.2)
    ax.plot(
        [0.120, 0.835],
        [y_bottom, y_bottom],
        transform=ax.transAxes,
        color=BLUE,
        lw=2.2,
    )
    source = Circle(
        (0.155, 0.423),
        0.042,
        transform=ax.transAxes,
        facecolor="white",
        edgecolor=GREEN,
        lw=2,
    )
    ax.add_patch(source)
    _arrow(ax, (0.155, 0.392), (0.155, 0.458), color=GREEN, width=1.7, mutation=12)
    _text(
        ax,
        0.155,
        0.305,
        "$j_{pump}(q,s_c,\\Delta p; b_0)$",
        size=10.4,
        color=GREEN,
    )
    _draw_capacitor(
        ax,
        0.325,
        y_top,
        y_bottom,
        "$\\tau_\\Psi$\neffective time",
    )
    _draw_resistor(ax, 0.490, y_top, y_bottom, "$j_{ATP}(\\Delta p,D_c)$", ORANGE)
    _draw_resistor(ax, 0.680, y_top, y_bottom, "$j_{leak}=g_L\\Delta p$", RED)
    _text(
        ax,
        0.875,
        0.423,
        "chemical balance\n$Z_T\\Delta pH,\\ \\tau_H$",
        size=10.0,
        color=BLUE,
        weight="bold",
    )
    _arrow(ax, (0.785, 0.423), (0.825, 0.423), color=BLUE, width=1.5)

    _box(
        ax,
        (0.022, 0.025),
        0.956,
        0.195,
        face="white",
        edge=GRAY,
        radius=0.014,
        linewidth=1.2,
    )
    equations = (
        "$V_0=1\\,\\mathrm{V},\\quad Z_T=2.303RT/F,\\quad \\Delta p=\\Delta\\Psi_m+Z_T\\Delta pH$",
        "$b_0=0.05,\\quad j_{pump}=[b_0+(1-b_0)q(1+k_cs_c)]$\n"
        "$\\times[1-\\Delta p/\\Delta p_{rev}]_+$",
        "$j_{return}=(g_{ATP}D_c+g_L)\\Delta p/V_0$",
        "$e_\\Psi=\\Delta\\Psi_m/\\Delta p,\\quad e_H=Z_T\\Delta pH/\\Delta p$",
        "$\\tau_\\Psi\\frac{d\\Delta\\Psi_m}{dt}=V_0(f_\\Psi j_{pump}-e_\\Psi j_{return})$",
        "$\\tau_H Z_T\\frac{d\\Delta pH}{dt}=V_0[(1-f_\\Psi)j_{pump}-e_Hj_{return}]$",
    )
    positions = (
        (0.182, 0.165),
        (0.500, 0.165),
        (0.818, 0.165),
        (0.182, 0.083),
        (0.500, 0.083),
        (0.818, 0.083),
    )
    equation_sizes = (9.9, 8.6, 9.9, 9.9, 9.9, 9.9)
    for (x, y), equation, size in zip(
        positions, equations, equation_sizes, strict=True
    ):
        _text(ax, x, y, equation, size=size)
    return _save(fig, "Fig2_minimal_electrochemical_control_proposal.png")


def figure3_cycle() -> Path:
    parameters = ElectrochemicalParameters()
    result = simulate_cycle(
        parameters,
        cycles=VALIDATION_CYCLES,
        steps_per_cycle=VALIDATION_STEPS_PER_CYCLE,
    )
    n = VALIDATION_STEPS_PER_CYCLE
    time = result["time"][-n:] - result["time"][-n]
    sl = slice(-n, None)
    fig, axes = plt.subplots(
        5,
        1,
        figsize=(13, 10.5),
        sharex=True,
        constrained_layout=True,
        gridspec_kw={"height_ratios": [1.05, 1, 1, 1, 0.72]},
    )
    axes[0].plot(
        time,
        result["etc_source_gain"][sl],
        color=GREEN,
        lw=2.5,
        label="ETC-source-gain factor",
    )
    axes[0].plot(
        time,
        result["atp_return_load"][sl],
        color=ORANGE,
        lw=2.1,
        ls="--",
        label="ATP-linked proton-return factor",
    )
    axes[0].legend(frameon=False, ncol=2, loc="upper right")
    axes[0].set_ylabel("imposed\nfactor")
    axes[0].set_ylim(0.05, 1.08)
    axes[1].plot(time, 1000 * result["delta_psi"][sl], color=BLUE, lw=2.3)
    axes[1].set_ylabel("$\\Delta\\Psi_m$ (mV)")
    axes[2].plot(time, result["delta_pH"][sl], color="#6A3D9A", lw=2.3)
    axes[2].set_ylabel("$\\Delta pH$\n(pH units)")
    axes[3].plot(time, 1000 * result["delta_p"][sl], color=INK, lw=2.4)
    axes[3].axhline(
        1000 * parameters.hysteresis_on_v,
        color=ORANGE,
        ls="--",
        lw=1.2,
    )
    axes[3].axhline(
        1000 * parameters.hysteresis_off_v,
        color=RED,
        ls="--",
        lw=1.2,
    )
    axes[3].set_ylabel("$\\Delta p$ (mV)")
    axes[3].text(
        0.995,
        1000 * parameters.hysteresis_on_v,
        "$p_{on}$",
        transform=axes[3].get_yaxis_transform(),
        ha="right",
        va="bottom",
        color=ORANGE,
        fontsize=9,
    )
    axes[3].text(
        0.995,
        1000 * parameters.hysteresis_off_v,
        "$p_{off}$",
        transform=axes[3].get_yaxis_transform(),
        ha="right",
        va="bottom",
        color=RED,
        fontsize=9,
    )
    axes[4].step(
        time,
        result["relay"][sl],
        where="post",
        color=ORANGE,
        lw=2.0,
    )
    axes[4].set_yticks((0, 1), labels=("$q=0$", "$q=1$"))
    axes[4].set_ylim(-0.15, 1.15)
    axes[4].set_ylabel("relay $q$\n(latent)")
    axes[4].set_xlabel("cell-cycle coordinate")
    for index, axis in enumerate(axes):
        _add_phase_context(axis, show_labels=index == 0)
        _panel_label(axis, chr(ord("A") + index))
        axis.grid(axis="y", alpha=0.18)
        axis.set_xlim(0, 1)
    return _save(fig, "Fig3_cycle_charge_discharge_draft.png")


def figure4_hysteresis() -> Path:
    parameters = ElectrochemicalParameters()
    sweep = sweep_hysteresis(parameters)
    result = simulate_cycle(
        parameters,
        cycles=VALIDATION_CYCLES,
        steps_per_cycle=VALIDATION_STEPS_PER_CYCLE,
    )
    n = VALIDATION_STEPS_PER_CYCLE
    phase = result["phase"][-n:]
    delta_psi_mV = 1000 * result["delta_psi"][-n:]
    delta_pH = result["delta_pH"][-n:]
    delta_p_mV = 1000 * result["delta_p"][-n:]
    relay = result["relay"][-n:]

    def phase_summary(values: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        means = np.array(
            [np.mean(values[phase == index]) for index in range(4)]
        )
        minima = np.array(
            [np.min(values[phase == index]) for index in range(4)]
        )
        maxima = np.array(
            [np.max(values[phase == index]) for index in range(4)]
        )
        return means, minima, maxima

    phase_psi = phase_summary(delta_psi_mV)
    phase_pH = phase_summary(delta_pH)
    phase_total = phase_summary(delta_p_mV)
    phase_duty = np.array(
        [100 * np.mean(relay[phase == index]) for index in range(4)]
    )

    fig = plt.figure(figsize=(14, 9), constrained_layout=True)
    grid = fig.add_gridspec(2, 3, height_ratios=(0.86, 1.14))
    axis_relay = fig.add_subplot(grid[0, :])
    axis_psi = fig.add_subplot(grid[1, 0])
    axis_pH = fig.add_subplot(grid[1, 1])
    axis_pmf = fig.add_subplot(grid[1, 2])
    fig.suptitle(
        "Two-threshold energetic memory and phase-resolved simulated states",
        fontsize=17,
        fontweight="bold",
    )

    up = sweep["direction"] == 1
    down = ~up
    axis_relay.axvspan(
        1000 * parameters.hysteresis_on_v,
        1000 * parameters.hysteresis_off_v,
        color=ORANGE_LIGHT,
        alpha=0.85,
        label="memory band: prior state retained",
    )
    axis_relay.plot(
        1000 * sweep["delta_p"][up],
        sweep["pump_command"][up],
        color=BLUE,
        lw=2.6,
        label="increasing Δp (charge)",
    )
    axis_relay.plot(
        1000 * sweep["delta_p"][down],
        sweep["pump_command"][down],
        color=ORANGE,
        lw=2.6,
        ls="--",
        label="decreasing Δp (discharge)",
    )
    for threshold, label, color in (
        (parameters.hysteresis_on_v, "$p_{on}=155$ mV", ORANGE),
        (parameters.hysteresis_off_v, "$p_{off}=190$ mV", RED),
    ):
        axis_relay.axvline(1000 * threshold, color=color, ls=":", lw=1.5)
        axis_relay.text(
            1000 * threshold,
            0.50,
            label,
            rotation=90,
            ha="right",
            va="center",
            color=color,
            fontsize=9.5,
        )
    axis_relay.annotate(
        "",
        xy=(186, 1.02),
        xytext=(165, 1.02),
        arrowprops={"arrowstyle": "-|>", "color": BLUE, "lw": 1.8},
    )
    axis_relay.annotate(
        "",
        xy=(160, -0.02),
        xytext=(182, -0.02),
        arrowprops={"arrowstyle": "-|>", "color": ORANGE, "lw": 1.8},
    )
    axis_relay.set(
        xlabel="imposed proton-motive force, Δp (mV)",
        ylabel="relay command $q$ (latent)",
        ylim=(-0.12, 1.13),
        xlim=(125, 215),
        yticks=(0, 1),
    )
    axis_relay.set_yticklabels(("$q=0$: low command", "$q=1$: high command"))
    axis_relay.legend(frameon=False, ncol=3, loc="center", fontsize=9.5)
    axis_relay.grid(axis="x", alpha=0.18)
    axis_relay.set_title(
        "A  The same Δp permits two commands inside the imposed memory band",
        loc="left",
        fontsize=12,
    )

    positions = np.arange(4)

    def range_panel(
        axis: plt.Axes,
        summary: tuple[np.ndarray, np.ndarray, np.ndarray],
        *,
        ylabel: str,
        title: str,
        decimals: int,
        ylim: tuple[float, float],
    ) -> None:
        means, minima, maxima = summary
        lower = means - minima
        upper = maxima - means
        markers = ("o", "s", "D", "^")
        for index, (color, marker) in enumerate(
            zip(PHASE_COLORS, markers, strict=True)
        ):
            axis.errorbar(
                [positions[index]],
                [means[index]],
                yerr=np.array([[lower[index]], [upper[index]]]),
                fmt=marker,
                markersize=8,
                color=color,
                ecolor=color,
                elinewidth=2.0,
                capsize=5,
                capthick=1.6,
                zorder=3,
            )
            axis.text(
                positions[index],
                means[index],
                f"  {means[index]:.{decimals}f}",
                ha="left",
                va="center",
                fontsize=8.6,
                color=color,
                fontweight="bold",
            )
        axis.set(
            xticks=positions,
            xticklabels=PHASE_NAMES,
            ylim=ylim,
            ylabel=ylabel,
            title=title,
        )
        for tick, color in zip(axis.get_xticklabels(), PHASE_COLORS, strict=True):
            tick.set_color(color)
            tick.set_fontweight("bold")
        axis.grid(axis="y", alpha=0.18)

    range_panel(
        axis_psi,
        phase_psi,
        ylabel="$\\Delta\\Psi_m$ (mV)",
        title="B  Electrical potential",
        decimals=1,
        ylim=(116, 154),
    )
    range_panel(
        axis_pH,
        phase_pH,
        ylabel="$\\Delta pH$ (pH units)",
        title="C  Matrix-to-IMS pH difference",
        decimals=3,
        ylim=(0.578, 0.646),
    )
    range_panel(
        axis_pmf,
        phase_total,
        ylabel="derived $\\Delta p$ (mV)",
        title="D  Total force and relay history",
        decimals=1,
        ylim=(150, 198),
    )
    axis_pmf.axhline(
        1000 * parameters.hysteresis_on_v,
        color=ORANGE,
        ls="--",
        lw=1.2,
        label="$p_{on}$",
    )
    axis_pmf.axhline(
        1000 * parameters.hysteresis_off_v,
        color=RED,
        ls="--",
        lw=1.2,
        label="$p_{off}$",
    )
    for index, value in enumerate(phase_duty):
        axis_pmf.text(
            positions[index],
            phase_total[2][index] + 2.0,
            f"$q=1$: {value:.1f}%",
            ha="center",
            va="bottom",
            fontsize=8.2,
            color=INK,
        )
    axis_pmf.legend(frameon=False, fontsize=8.5, ncol=2, loc="lower left")
    fig.text(
        0.5,
        -0.006,
        "Points are within-phase means; whiskers are within-phase minima and maxima in the final simulated cycle. q is latent. Values are consequences of the prescribed program, not universal phase norms.",
        ha="center",
        color=MUTED,
        fontsize=9.8,
    )
    return _save(fig, "Fig4_hysteresis_state_loop_draft.png")


def figure4_phase_summary() -> Path:
    """Render only the phase-resolved outputs retained for manuscript Fig 4."""

    parameters = ElectrochemicalParameters()
    result = simulate_cycle(
        parameters,
        cycles=VALIDATION_CYCLES,
        steps_per_cycle=VALIDATION_STEPS_PER_CYCLE,
    )
    n = VALIDATION_STEPS_PER_CYCLE
    phase = result["phase"][-n:]
    relay = result["relay"][-n:]

    def summarize(values: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        means = np.array([np.mean(values[phase == index]) for index in range(4)])
        minima = np.array([np.min(values[phase == index]) for index in range(4)])
        maxima = np.array([np.max(values[phase == index]) for index in range(4)])
        return means, minima, maxima

    summaries = (
        summarize(1000 * result["delta_psi"][-n:]),
        summarize(result["delta_pH"][-n:]),
        summarize(1000 * result["delta_p"][-n:]),
    )
    duty = np.array([100 * np.mean(relay[phase == index]) for index in range(4)])

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.8), constrained_layout=True)
    positions = np.arange(4)
    markers = ("o", "s", "D", "^")
    specifications = (
        ("$\\Delta\\Psi_m$ (mV)", "{:.1f}", (116, 153)),
        ("$\\Delta pH$ (pH units)", "{:.3f}", (0.578, 0.642)),
        ("derived $\\Delta p$ (mV)", "{:.1f}", (150, 193)),
    )

    for panel_index, (axis, summary, specification) in enumerate(
        zip(axes, summaries, specifications)
    ):
        means, minima, maxima = summary
        ylabel, number_format, limits = specification
        for index, (position, mean, low, high) in enumerate(
            zip(positions, means, minima, maxima)
        ):
            axis.errorbar(
                position,
                mean,
                yerr=[[mean - low], [high - mean]],
                fmt=markers[index],
                ms=8,
                color=PHASE_COLORS[index],
                ecolor=PHASE_COLORS[index],
                elinewidth=1.8,
                capsize=4,
                capthick=1.5,
                zorder=3,
            )
            axis.annotate(
                number_format.format(mean),
                (position, mean),
                xytext=(6, 0),
                textcoords="offset points",
                ha="left",
                va="center",
                color=PHASE_COLORS[index],
                fontsize=9,
                fontweight="bold",
            )
        axis.set_ylabel(ylabel)
        axis.set_ylim(*limits)
        axis.set_xlim(-0.15, 3.15)
        axis.set_xticks(positions, PHASE_NAMES)
        for tick, color in zip(axis.get_xticklabels(), PHASE_COLORS):
            tick.set_color(color)
            tick.set_fontweight("bold")
        axis.grid(axis="y", alpha=0.18)
        _panel_label(axis, chr(ord("A") + panel_index))

    axes[2].set_xticks(
        positions,
        [
            f"{phase_name}\n$q=1$: {phase_duty:.1f}%"
            for phase_name, phase_duty in zip(PHASE_NAMES, duty)
        ],
    )
    for tick, color in zip(axes[2].get_xticklabels(), PHASE_COLORS):
        tick.set_color(color)
        tick.set_fontweight("bold")
    for value, label, color in (
        (1000 * parameters.hysteresis_on_v, "$p_{on}$", ORANGE),
        (1000 * parameters.hysteresis_off_v, "$p_{off}$", RED),
    ):
        axes[2].axhline(value, color=color, lw=1.1, ls="--", zorder=1)
        axes[2].text(
            0.99,
            value,
            label,
            transform=axes[2].get_yaxis_transform(),
            ha="right",
            va="bottom",
            color=color,
            fontsize=8.5,
        )

    return _save(fig, "Fig4_phase_resolved_outputs.png")


def figure5_robustness() -> Path:
    artifact_dir = ROOT / "artifacts"
    report = json.loads(
        (artifact_dir / "electrochemical_minimal_validation.json").read_text(
            encoding="utf-8"
        )
    )
    with (artifact_dir / "electrochemical_switching_regime_map.csv").open(
        newline="", encoding="utf-8"
    ) as handle:
        regime_rows = list(csv.DictReader(handle))
    with (artifact_dir / "electrochemical_robustness.csv").open(
        newline="", encoding="utf-8"
    ) as handle:
        robustness_rows = list(csv.DictReader(handle))

    fig, axes = plt.subplots(2, 2, figsize=(14, 10), constrained_layout=True)
    fig.suptitle(
        "Numerical validation and parameter-information limits",
        fontsize=17,
        fontweight="bold",
    )

    stability = report["cycle_map_stability"]["finite_difference_calculations"]
    fractions = np.array(
        [float(item["finite_difference_fraction"]) for item in stability]
    )
    multiplier_1 = np.array(
        [float(item["return_map_eigenvalues"][0]["modulus"]) for item in stability]
    )
    multiplier_2 = np.array(
        [float(item["return_map_eigenvalues"][1]["modulus"]) for item in stability]
    )
    axes[0, 0].plot(
        100 * fractions,
        multiplier_1,
        marker="o",
        color=BLUE,
        lw=2.2,
        label="$|\\lambda_1|$",
    )
    axes[0, 0].plot(
        100 * fractions,
        multiplier_2,
        marker="o",
        color=ORANGE,
        lw=2.2,
        label="$|\\lambda_2|$",
    )
    axes[0, 0].axhline(1, color=RED, ls="--", lw=1.4, label="unit boundary")
    axes[0, 0].set(
        xlabel="finite-difference perturbation (% of state scale)",
        ylabel="return-map eigenvalue modulus",
        title="A  Local return-map stability",
        ylim=(0, 1.08),
    )
    axes[0, 0].legend(frameon=False, ncol=3, fontsize=9)
    axes[0, 0].grid(alpha=0.2)

    pump_scales = np.array(
        sorted({float(row["pump_scale"]) for row in regime_rows})
    )
    leak_scales = np.array(
        sorted({float(row["leak_scale"]) for row in regime_rows})
    )
    regime_codes = {
        "continuously_engaged": 0,
        "two_switch_cycle": 1,
        "other_switching": 2,
    }
    regime_grid = np.empty((len(leak_scales), len(pump_scales)))
    regime_lookup = {
        (float(row["leak_scale"]), float(row["pump_scale"])): regime_codes[
            row["regime"]
        ]
        for row in regime_rows
    }
    for row_index, leak_scale in enumerate(leak_scales):
        for column_index, pump_scale in enumerate(pump_scales):
            regime_grid[row_index, column_index] = regime_lookup[
                (leak_scale, pump_scale)
            ]
    regime_colormap = matplotlib.colors.ListedColormap(
        ("#B7D4F4", "#54A86B", "#F3B56C")
    )
    axes[0, 1].imshow(
        regime_grid,
        origin="lower",
        aspect="auto",
        extent=(
            pump_scales.min(),
            pump_scales.max(),
            leak_scales.min(),
            leak_scales.max(),
        ),
        cmap=regime_colormap,
        vmin=-0.5,
        vmax=2.5,
        interpolation="nearest",
    )
    axes[0, 1].set(
        xlabel="normalized ETC-source scale",
        ylabel="proton-leak scale",
        title="B  Switching patterns under pump and leak changes",
    )
    axes[0, 1].scatter(
        [1.0],
        [1.0],
        marker="*",
        s=130,
        facecolor="white",
        edgecolor=INK,
        linewidth=1.3,
        zorder=4,
    )
    axes[0, 1].legend(
        handles=[
            Patch(facecolor="#B7D4F4", label="continuously engaged"),
            Patch(facecolor="#54A86B", label="two-switch cycle"),
            Patch(facecolor="#F3B56C", label="other switching"),
            plt.Line2D(
                [],
                [],
                marker="*",
                markerfacecolor="white",
                markeredgecolor=INK,
                markersize=10,
                ls="",
                label="reference",
            ),
        ],
        frameon=False,
        fontsize=8.5,
        loc="upper left",
    )

    delta_p_min = np.array(
        [float(row["min_delta_p_mV"]) for row in robustness_rows]
    )
    delta_p_max = np.array(
        [float(row["max_delta_p_mV"]) for row in robustness_rows]
    )
    switches = np.array(
        [int(float(row["switches_per_cycle"])) for row in robustness_rows]
    )
    switch_colormap = matplotlib.colors.ListedColormap(
        ("#6A3D9A", "#2A9D8F", "#E9C46A")
    )
    switch_norm = matplotlib.colors.BoundaryNorm((0.5, 1.5, 2.5, 3.5), 3)
    scatter = axes[1, 0].scatter(
        delta_p_min,
        delta_p_max,
        c=switches,
        cmap=switch_colormap,
        norm=switch_norm,
        s=34,
        alpha=0.85,
        edgecolor="white",
        linewidth=0.35,
    )
    baseline = report["baseline"]
    axes[1, 0].scatter(
        [baseline["min_delta_p_mV"]],
        [baseline["max_delta_p_mV"]],
        marker="*",
        s=145,
        facecolor="white",
        edgecolor=INK,
        linewidth=1.3,
        zorder=5,
    )
    axes[1, 0].set(
        xlabel="minimum $\\Delta p$ (mV)",
        ylabel="maximum $\\Delta p$ (mV)",
        title="C  ±20% parameter stress test (n=128)",
        xlim=(delta_p_min.min() - 2, delta_p_min.max() + 2),
        ylim=(delta_p_max.min() - 2, delta_p_max.max() + 2),
    )
    axes[1, 0].grid(alpha=0.18)
    colorbar = fig.colorbar(
        scatter,
        ax=axes[1, 0],
        label="relay switches per cycle",
        ticks=(1, 2, 3),
    )
    colorbar.ax.set_yticklabels(("1", "2", "3"))
    axes[1, 0].text(
        0.02,
        0.97,
        "128/128 remained inside the prespecified broad screening window",
        transform=axes[1, 0].transAxes,
        ha="left",
        va="top",
        fontsize=9,
        color=MUTED,
    )

    singular_values = np.array(
        report["local_identifiability"]["singular_values"], dtype=float
    )
    axes[1, 1].bar(
        np.arange(1, len(singular_values) + 1),
        singular_values,
        color=BLUE,
    )
    axes[1, 1].set_yscale("log")
    axes[1, 1].set(
        xlabel="ordered sensitivity direction",
        ylabel="singular value (log; scaled synthetic outputs)",
        title="D  Local scaled sensitivity across four protocols",
        xticks=np.arange(1, len(singular_values) + 1),
    )
    axes[1, 1].grid(axis="y", alpha=0.2)
    axes[1, 1].text(
        0.98,
        0.96,
        f"rank 7/7\ncondition number {report['local_identifiability']['condition_number']:.1f}",
        transform=axes[1, 1].transAxes,
        ha="right",
        va="top",
        fontsize=10,
        color=MUTED,
    )
    fig.text(
        0.5,
        -0.008,
        "A–C are numerical stress tests, not estimates of biological population variability. D is a noise-free local sensitivity calculation, not an identifiability certificate.",
        ha="center",
        fontsize=9.5,
        color=MUTED,
    )
    return _save(fig, "Fig5_robustness_draft.png")


def figure5_predictions() -> Path:
    base = ElectrochemicalParameters()
    conditions = (
        ("Baseline", base, {}, INK),
        ("Leak 1.8×", base, {"leak_scale": 1.8}, RED),
        ("ATP-linked proton return 1.3×", base, {"demand_scale": 1.30}, "#7A4EA3"),
        ("ETC-source scale 0.6×", base, {"pump_scale": 0.60}, ORANGE),
        ("ETC-source scale 0.3×", base, {"pump_scale": 0.30}, BLUE),
    )
    simulations: dict[str, dict[str, np.ndarray]] = {}
    for label, parameters, protocol, color in conditions:
        simulations[label] = simulate_cycle(
            parameters,
            cycles=VALIDATION_CYCLES,
            steps_per_cycle=VALIDATION_STEPS_PER_CYCLE,
            **protocol,
        )

    fig = plt.figure(figsize=(14, 9.5), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, height_ratios=(1.0, 0.78))
    axis_load = fig.add_subplot(grid[0, 0])
    axis_capacity = fig.add_subplot(grid[0, 1])
    axis_summary = fig.add_subplot(grid[1, :])
    condition_lookup = {
        label: (parameters, protocol, color)
        for label, parameters, protocol, color in conditions
    }
    n = VALIDATION_STEPS_PER_CYCLE
    for label in ("Baseline", "Leak 1.8×", "ATP-linked proton return 1.3×"):
        result = simulations[label]
        time = result["time"][-n:] - result["time"][-n]
        color = condition_lookup[label][2]
        linestyle = "-" if label == "Baseline" else "--"
        axis_load.plot(
            time,
            1000 * result["delta_p"][-n:],
            lw=2.2,
            color=color,
            ls=linestyle,
            label=label,
        )
    for label in ("Baseline", "ETC-source scale 0.6×", "ETC-source scale 0.3×"):
        result = simulations[label]
        time = result["time"][-n:] - result["time"][-n]
        color = condition_lookup[label][2]
        linestyle = "-" if label == "Baseline" else "--"
        axis_capacity.plot(
            time,
            1000 * result["delta_p"][-n:],
            lw=2.2,
            color=color,
            ls=linestyle,
            label=label,
        )
    for panel_index, axis in enumerate((axis_load, axis_capacity)):
        _add_phase_context(axis, show_labels=True)
        axis.axhline(
            1000 * base.hysteresis_on_v,
            color=ORANGE,
            ls=":",
            lw=1.1,
        )
        axis.axhline(
            1000 * base.hysteresis_off_v,
            color=RED,
            ls=":",
            lw=1.1,
        )
        axis.set(
            xlim=(0, 1),
            xlabel="cell-cycle coordinate",
            ylabel="$\\Delta p$ (mV)",
        )
        axis.text(
            0.99,
            1000 * base.hysteresis_on_v,
            "$p_{on}$",
            transform=axis.get_yaxis_transform(),
            ha="right",
            va="bottom",
            color=ORANGE,
            fontsize=8.5,
        )
        axis.text(
            0.99,
            1000 * base.hysteresis_off_v,
            "$p_{off}$",
            transform=axis.get_yaxis_transform(),
            ha="right",
            va="bottom",
            color=RED,
            fontsize=8.5,
        )
        axis.legend(
            frameon=True,
            facecolor="white",
            framealpha=0.9,
            edgecolor="none",
            fontsize=9,
            loc="lower left",
        )
        axis.grid(axis="y", alpha=0.18)
        _panel_label(axis, chr(ord("A") + panel_index))

    labels = [item[0] for item in conditions]
    duties: list[float] = []
    switch_counts: list[int] = []
    for label in labels:
        relay = simulations[label]["relay"][-n:]
        duties.append(100 * float(np.mean(relay)))
        switch_counts.append(int(np.count_nonzero(np.diff(relay))))
    positions = np.arange(len(labels))
    colors = [item[3] for item in conditions]
    bars = axis_summary.bar(
        positions,
        duties,
        color=colors,
        width=0.66,
        edgecolor="white",
    )
    for bar, duty, switches in zip(bars, duties, switch_counts, strict=True):
        axis_summary.text(
            bar.get_x() + bar.get_width() / 2,
            duty + 3,
            f"{duty:.1f}%\n{switches} switches",
            ha="center",
            va="bottom",
            fontsize=9.5,
            fontweight="bold",
        )
    axis_summary.set(
        xticks=positions,
        xticklabels=(
            "Baseline",
            "Leak\n1.8×",
            "ATP-linked return\n1.3×",
            "ETC-source scale\n0.6×",
            "ETC-source scale\n0.3×",
        ),
        ylim=(0, 118),
        ylabel="$q=1$ fraction (%)",
    )
    axis_summary.grid(axis="y", alpha=0.18)
    _panel_label(axis_summary, "C")
    return _save(fig, "Fig5_perturbation_predictions.png")


def _write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"No rows supplied for {path}")
    fieldnames: list[str] = []
    for row in rows:
        for field in row:
            if field not in fieldnames:
                fieldnames.append(field)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _publish_primary(fig: plt.Figure, draft_name: str, label: str) -> Path:
    """Save a primary figure and update only its numbered PLOS copies."""

    draft = _save(fig, draft_name)
    PLOS_OUT.mkdir(parents=True, exist_ok=True)
    png_target = PLOS_OUT / f"{label}.png"
    tif_target = PLOS_OUT / f"{label}.tif"
    shutil.copy2(draft, png_target)
    with Image.open(draft) as source:
        prepared = source.convert("RGB")
        prepared.thumbnail((2250, 2625), Image.Resampling.LANCZOS)
        prepared.save(
            tif_target,
            format="TIFF",
            dpi=(300, 300),
            compression="tiff_lzw",
        )
    return draft


def _opaque_legend(axis: plt.Axes, **kwargs):
    defaults = {
        "frameon": True,
        "facecolor": "white",
        "framealpha": 1.0,
        "edgecolor": "#D8DDE2",
        "fontsize": 8.4,
    }
    defaults.update(kwargs)
    return axis.legend(**defaults)


def _quiet_axis(axis: plt.Axes, panel: str) -> None:
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", color="#D7DDE2", alpha=0.55, lw=0.65)
    _panel_label(axis, panel)


def _read_cycle_trace() -> tuple[dict[str, np.ndarray], list[dict[str, str]]]:
    """Return one event-resolved orbit from the validated periodic point."""

    hybrid = json.loads(
        (
            ROOT
            / "artifacts"
            / "electrochemical_hybrid_numerics_validation.json"
        ).read_text(encoding="utf-8")
    )
    point = hybrid["periodic_point"]
    result = simulate_cycle(
        ElectrochemicalParameters(),
        cycles=1,
        steps_per_cycle=4000,
        initial_delta_psi=float(point["delta_psi_v"]),
        initial_delta_ph=float(point["delta_pH"]),
        initial_relay=int(point["relay"]),
        max_internal_step=1.0 / 128.0,
        relative_tolerance=1e-11,
        absolute_tolerance=1e-13,
    )
    arrays = {
        field: np.asarray(result[field])
        for field in (
            "time",
            "phase",
            "etc_source_gain",
            "atp_return_load",
            "relay",
            "delta_psi",
            "delta_pH",
            "delta_p",
            "pump_flux_equivalent",
            "atp_return_flux_equivalent",
            "leak_flux_equivalent",
        )
    }
    arrays["cycle_coordinate"] = arrays["time"]
    return arrays, []


def _read_event_itinerary() -> list[dict[str, object]]:
    path = ROOT / "artifacts" / "electrochemical_hybrid_event_itinerary.csv"
    with path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    return [
        {
            "time_cycles": float(row["time_cycles"]),
            "from_relay": int(row["from_relay"]),
            "to_relay": int(row["to_relay"]),
            "direction": row["direction"],
            "phase": row["phase"],
            "threshold_v": float(row["threshold_v"]),
            "delta_p_at_event_v": float(row["delta_p_at_event_v"]),
            "delta_psi_v": float(row["delta_psi_v"]),
            "delta_pH": float(row["delta_pH"]),
        }
        for row in rows
    ]


def figure3_primary() -> Path:
    """Event-resolved nominal orbit with no in-graphic title."""

    trace, _ = _read_cycle_trace()
    events = _read_event_itinerary()
    parameters = ElectrochemicalParameters()
    time = trace["cycle_coordinate"]

    fig, axes = plt.subplots(
        4,
        1,
        figsize=(11.8, 8.8),
        sharex=True,
        constrained_layout=True,
        gridspec_kw={"height_ratios": (0.85, 1.0, 1.0, 0.82)},
    )

    axes[0].plot(
        time,
        trace["etc_source_gain"],
        color=GREEN,
        lw=2.2,
        label="$s_c$",
    )
    axes[0].plot(
        time,
        trace["atp_return_load"],
        color=ORANGE,
        lw=2.0,
        ls="--",
        label="$D_c$",
    )
    axes[0].set_ylabel("imposed\nfactor")
    axes[0].set_ylim(0.05, 1.08)
    _opaque_legend(axes[0], loc="upper right", ncol=2)

    axes[1].plot(
        time,
        1000.0 * trace["delta_psi"],
        color=BLUE,
        lw=2.2,
        label="$\\Delta\\Psi_m$",
    )
    axes[1].set_ylabel("$\\Delta\\Psi_m$ (mV)", color=BLUE)
    axes[1].tick_params(axis="y", labelcolor=BLUE)
    pH_axis = axes[1].twinx()
    pH_axis.plot(
        time,
        trace["delta_pH"],
        color=PURPLE,
        lw=2.0,
        label="$\\Delta pH$",
    )
    pH_axis.set_ylabel("$\\Delta pH$ (pH units)", color=PURPLE)
    pH_axis.tick_params(axis="y", labelcolor=PURPLE)
    pH_axis.spines["top"].set_visible(False)
    axes[1].legend(
        handles=[
            Line2D([], [], color=BLUE, lw=2.2, label="$\\Delta\\Psi_m$"),
            Line2D([], [], color=PURPLE, lw=2.0, label="$\\Delta pH$"),
        ],
        loc="upper right",
        ncol=2,
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="#D8DDE2",
        fontsize=8.4,
    )

    axes[2].plot(
        time,
        1000.0 * trace["delta_p"],
        color=INK,
        lw=2.35,
        label="$\\Delta p$",
    )
    threshold_handles = []
    for value, color, label in (
        (parameters.hysteresis_on_v, ORANGE, "$p_{on}$"),
        (parameters.hysteresis_off_v, RED, "$p_{off}$"),
    ):
        axes[2].axhline(1000.0 * value, color=color, lw=1.1, ls="--")
        threshold_handles.append(
            Line2D([], [], color=color, lw=1.1, ls="--", label=label)
        )
    event_handles = []
    for event in events:
        color = RED if event["direction"] == "rising_off" else ORANGE
        marker = "v" if event["direction"] == "rising_off" else "^"
        label = "$q:1\\to0$" if event["direction"] == "rising_off" else "$q:0\\to1$"
        for axis in (axes[1], axes[2], axes[3]):
            axis.axvline(
                float(event["time_cycles"]),
                color=color,
                lw=0.9,
                ls=":",
                alpha=0.82,
            )
        axes[2].scatter(
            [event["time_cycles"]],
            [1000.0 * float(event["delta_p_at_event_v"])],
            marker=marker,
            s=52,
            facecolor="white",
            edgecolor=color,
            linewidth=1.5,
            zorder=5,
        )
        event_handles.append(
            Line2D(
                [],
                [],
                marker=marker,
                markerfacecolor="white",
                markeredgecolor=color,
                color="none",
                label=label,
            )
        )
    axes[2].set_ylabel("$\\Delta p$ (mV)")
    axes[2].legend(
        handles=threshold_handles + event_handles,
        loc="upper right",
        ncol=4,
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="#D8DDE2",
        fontsize=8.1,
    )

    axes[3].step(
        time,
        trace["relay"],
        where="post",
        color=ORANGE,
        lw=2.1,
        label="$q$",
    )
    axes[3].plot(
        time,
        trace["pump_flux_equivalent"],
        color=GREEN,
        lw=1.9,
        label="$j_{pump}$",
    )
    axes[3].set_ylim(-0.08, 1.08)
    axes[3].set_yticks((0, 0.5, 1.0))
    axes[3].set_ylabel("command /\nflux equivalent")
    axes[3].set_xlabel("cell-cycle coordinate")
    _opaque_legend(axes[3], loc="upper right", ncol=2)

    for index, axis in enumerate(axes):
        _add_phase_context(axis, show_labels=index == 0)
        axis.set_xlim(0.0, 1.0)
        _quiet_axis(axis, chr(ord("A") + index))

    source_rows = []
    for index in range(len(time)):
        source_rows.append(
            {
                "cycle_coordinate": float(time[index]),
                "phase": PHASE_NAMES[int(trace["phase"][index])],
                "etc_source_gain": float(trace["etc_source_gain"][index]),
                "atp_return_load": float(trace["atp_return_load"][index]),
                "delta_psi_mV": float(1000.0 * trace["delta_psi"][index]),
                "delta_pH": float(trace["delta_pH"][index]),
                "delta_p_mV": float(1000.0 * trace["delta_p"][index]),
                "relay_command": int(round(trace["relay"][index])),
                "pump_flux_equivalent": float(
                    trace["pump_flux_equivalent"][index]
                ),
            }
        )
    _write_rows(ROOT / "artifacts" / "Fig3_source_data.csv", source_rows)
    _write_rows(
        ROOT / "artifacts" / "Fig3_event_source_data.csv",
        events,
    )
    return _publish_primary(
        fig,
        "Fig3_cycle_charge_discharge_draft.png",
        "Fig3",
    )


def figure4_primary() -> Path:
    """Phase-resolved simulated ranges, command duty, and ETC-source flux."""

    trace, _ = _read_cycle_trace()
    valid = trace["cycle_coordinate"] < 1.0 - 1e-12
    phase = trace["phase"][valid].astype(int)
    positions = np.arange(len(PHASE_NAMES))

    def summary(values: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        values = values[valid]
        return (
            np.asarray([np.mean(values[phase == i]) for i in positions]),
            np.asarray([np.min(values[phase == i]) for i in positions]),
            np.asarray([np.max(values[phase == i]) for i in positions]),
        )

    psi = summary(1000.0 * trace["delta_psi"])
    pH = summary(trace["delta_pH"])
    pmf = summary(1000.0 * trace["delta_p"])
    command_duty = np.asarray(
        [
            100.0 * np.mean(trace["relay"][valid][phase == i])
            for i in positions
        ]
    )
    pump_mean = np.asarray(
        [
            np.mean(trace["pump_flux_equivalent"][valid][phase == i])
            for i in positions
        ]
    )

    fig, axes = plt.subplots(
        1,
        4,
        figsize=(14.0, 4.7),
        constrained_layout=True,
        gridspec_kw={"width_ratios": (1.0, 1.0, 1.0, 1.12)},
    )
    specifications = (
        (psi, "$\\Delta\\Psi_m$ (mV)", "{:.1f}"),
        (pH, "$\\Delta pH$ (pH units)", "{:.3f}"),
        (pmf, "derived $\\Delta p$ (mV)", "{:.1f}"),
    )
    markers = ("o", "s", "D", "^")
    for panel, (axis, specification) in enumerate(zip(axes[:3], specifications)):
        (means, minima, maxima), ylabel, number_format = specification
        for i in positions:
            axis.errorbar(
                i,
                means[i],
                yerr=[[means[i] - minima[i]], [maxima[i] - means[i]]],
                fmt=markers[i],
                ms=7.0,
                color=PHASE_COLORS[i],
                ecolor=PHASE_COLORS[i],
                elinewidth=1.7,
                capsize=3.5,
                capthick=1.3,
                zorder=3,
            )
            axis.annotate(
                number_format.format(means[i]),
                (i, means[i]),
                xytext=(5, 0),
                textcoords="offset points",
                va="center",
                color=PHASE_COLORS[i],
                fontsize=8.2,
                fontweight="bold",
            )
        span = float(maxima.max() - minima.min())
        pad = max(0.10 * span, 1e-6)
        axis.set_ylim(float(minima.min() - pad), float(maxima.max() + pad))
        axis.set_ylabel(ylabel)
        axis.set_xticks(positions, PHASE_NAMES)
        for tick, color in zip(axis.get_xticklabels(), PHASE_COLORS):
            tick.set_color(color)
            tick.set_fontweight("bold")
        _quiet_axis(axis, chr(ord("A") + panel))

    axes[0].legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                color=INK,
                markerfacecolor="white",
                lw=1.5,
                label="mean; within-phase min–max",
            )
        ],
        loc="lower left",
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="#D8DDE2",
        fontsize=7.8,
    )

    bars = axes[3].bar(
        positions,
        command_duty,
        color=PHASE_COLORS,
        width=0.62,
        alpha=0.82,
        edgecolor="white",
        label="$q=1$ fraction",
    )
    axes[3].set_ylim(0.0, 108.0)
    axes[3].set_ylabel("$q=1$ fraction (%)")
    axes[3].set_xticks(positions, PHASE_NAMES)
    for tick, color in zip(axes[3].get_xticklabels(), PHASE_COLORS):
        tick.set_color(color)
        tick.set_fontweight("bold")
    for bar, duty in zip(bars, command_duty):
        axes[3].text(
            bar.get_x() + bar.get_width() / 2,
            duty + 2.0,
            f"{duty:.1f}",
            ha="center",
            va="bottom",
            fontsize=7.8,
            color=INK,
        )
    flux_axis = axes[3].twinx()
    flux_axis.plot(
        positions,
        pump_mean,
        color=INK,
        marker="o",
        markerfacecolor="white",
        markeredgecolor=GREEN,
        markeredgewidth=1.6,
        lw=1.6,
        label="mean $j_{pump}$",
    )
    flux_axis.set_ylabel("mean $j_{pump}$ (flux equivalent)", color=GREEN)
    flux_axis.tick_params(axis="y", labelcolor=GREEN)
    flux_axis.spines["top"].set_visible(False)
    axes[3].legend(
        handles=[
            Patch(facecolor=GRAY, alpha=0.82, label="$q=1$ fraction"),
            Line2D(
                [],
                [],
                color=INK,
                marker="o",
                markerfacecolor="white",
                markeredgecolor=GREEN,
                label="mean $j_{pump}$",
            ),
        ],
        loc="upper center",
        ncol=1,
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="#D8DDE2",
        fontsize=7.8,
    )
    _quiet_axis(axes[3], "D")

    phase_rows = []
    for i, name in enumerate(PHASE_NAMES):
        phase_rows.append(
            {
                "phase": name,
                "mean_delta_psi_mV": float(psi[0][i]),
                "min_delta_psi_mV": float(psi[1][i]),
                "max_delta_psi_mV": float(psi[2][i]),
                "mean_delta_pH": float(pH[0][i]),
                "min_delta_pH": float(pH[1][i]),
                "max_delta_pH": float(pH[2][i]),
                "mean_delta_p_mV": float(pmf[0][i]),
                "min_delta_p_mV": float(pmf[1][i]),
                "max_delta_p_mV": float(pmf[2][i]),
                "relay_on_fraction_percent": float(command_duty[i]),
                "mean_pump_flux_equivalent": float(pump_mean[i]),
            }
        )
    _write_rows(ROOT / "artifacts" / "Fig4_source_data.csv", phase_rows)
    return _publish_primary(
        fig,
        "Fig4_phase_resolved_outputs.png",
        "Fig4",
    )


def _figure5_technical_validation_archive() -> Path:
    """Retain the former technical validation panel for provenance only."""

    artifact_dir = ROOT / "artifacts"
    hybrid = json.loads(
        (artifact_dir / "electrochemical_hybrid_numerics_validation.json").read_text(
            encoding="utf-8"
        )
    )
    discrimination = json.loads(
        (artifact_dir / "electrochemical_model_discrimination.json").read_text(
            encoding="utf-8"
        )
    )
    with (artifact_dir / "electrochemical_controller_comparison.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        comparison_rows = list(csv.DictReader(stream))

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.1), constrained_layout=True)

    calculations = hybrid["finite_difference_poincare"]["calculations"]
    fractions = np.asarray(
        [100.0 * float(item["state_scale_fraction"]) for item in calculations]
    )
    lambda_1 = np.asarray(
        [float(item["eigenvalues"][0]["modulus"]) for item in calculations]
    )
    lambda_2 = np.asarray(
        [float(item["eigenvalues"][1]["modulus"]) for item in calculations]
    )
    saltation_values = [
        float(item["modulus"])
        for item in hybrid["saltation_monodromy"]["eigenvalues"]
    ]
    axes[0, 0].plot(
        fractions,
        lambda_1,
        "o-",
        color=BLUE,
        lw=1.8,
        ms=5,
        label="$|\\lambda_1|$",
    )
    axes[0, 0].plot(
        fractions,
        lambda_2,
        "s-",
        color=ORANGE,
        lw=1.8,
        ms=5,
        label="$|\\lambda_2|$",
    )
    axes[0, 0].axhline(
        saltation_values[0],
        color=BLUE,
        lw=1.2,
        ls="--",
    )
    axes[0, 0].axhline(
        saltation_values[1],
        color=ORANGE,
        lw=1.2,
        ls="--",
    )
    axes[0, 0].axhline(1.0, color=INK, lw=1.0, ls=":")
    axes[0, 0].set_xscale("log")
    axes[0, 0].set_ylim(0.25, 1.03)
    axes[0, 0].set_xlabel("finite-difference step (% of state scale)")
    axes[0, 0].set_ylabel("Floquet-multiplier modulus")
    axes[0, 0].legend(
        handles=[
            Line2D([], [], color=BLUE, marker="o", label="$|\\lambda_1|$"),
            Line2D([], [], color=ORANGE, marker="s", label="$|\\lambda_2|$"),
            Line2D([], [], color=INK, ls="--", label="saltation result"),
            Line2D([], [], color=INK, ls=":", label="unit boundary"),
        ],
        loc="lower right",
        ncol=1,
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="#D8DDE2",
        fontsize=7.7,
    )
    _quiet_axis(axes[0, 0], "A")

    model_labels = {
        "two_threshold_relay": "two-threshold relay",
        "memoryless_sigmoid": "memoryless sigmoid",
        "single_threshold_relaxation": "single threshold + relaxation",
    }
    model_colors = {
        "two_threshold_relay": BLUE,
        "single_threshold_relaxation": "#8D98A3",
        "memoryless_sigmoid": ORANGE,
    }
    comparison_rows = [
        row for row in comparison_rows if row["controller_kind"] in model_labels
    ]
    comparison_rows.sort(key=lambda row: int(row["heldout_rank"]))
    if len(comparison_rows) != 3:
        raise ValueError(
            "Figure 5B requires exactly the three preregistered ranked controller "
            "families."
        )
    y = np.arange(len(comparison_rows))
    delta_nll = np.asarray(
        [
            float(row["delta_heldout_nll_per_observation"])
            for row in comparison_rows
        ]
    )
    for position, value, row in zip(y, delta_nll, comparison_rows):
        color = model_colors[row["controller_kind"]]
        axes[0, 1].hlines(
            position,
            0.0,
            value,
            color=color,
            lw=2.2,
        )
        axes[0, 1].plot(
            value,
            position,
            marker="o",
            ms=7.0,
            color=color,
            markerfacecolor="white",
            markeredgewidth=2.0,
        )
    axes[0, 1].set_yticks(
        y,
        [model_labels[row["controller_kind"]] for row in comparison_rows],
    )
    axes[0, 1].invert_yaxis()
    axes[0, 1].set_xlabel(
        "held-out $\\Delta$NLL per observation\n(lower is better)"
    )
    for position, value, row in zip(y, delta_nll, comparison_rows):
        nrmse = float(row["mean_heldout_trajectory_nrmse"])
        axes[0, 1].text(
            value + 0.35,
            position,
            f"{value:.2f}; NRMSE {nrmse:.3f}",
            va="center",
            ha="left",
            fontsize=7.7,
            color=INK,
        )
    axes[0, 1].set_xlim(-0.8, max(15.0, float(delta_nll.max() + 2.5)))
    _quiet_axis(axes[0, 1], "B")

    recovery = discrimination["noisy_parameter_recovery"]["parameter_summary"]
    parameter_order = (
        "electrical_storage_time",
        "chemical_storage_time",
        "proton_leak_conductance",
        "atp_load_conductance",
        "cell_cycle_pump_gain",
        "hysteresis_on_v",
        "hysteresis_off_v",
    )
    parameter_labels = (
        "$\\tau_\\Psi$",
        "$\\tau_H$",
        "$g_L$",
        "$g_{ATP}$",
        "$k_c$",
        "$p_{on}$",
        "$p_{off}$",
    )
    medians = np.asarray(
        [
            float(recovery[name]["median_estimate"])
            / float(recovery[name]["truth"])
            for name in parameter_order
        ]
    )
    lower = np.asarray(
        [
            float(recovery[name]["replicate_quantile_05"])
            / float(recovery[name]["truth"])
            for name in parameter_order
        ]
    )
    upper = np.asarray(
        [
            float(recovery[name]["replicate_quantile_95"])
            / float(recovery[name]["truth"])
            for name in parameter_order
        ]
    )
    recovery_y = np.arange(len(parameter_order))
    axes[1, 0].errorbar(
        medians,
        recovery_y,
        xerr=(medians - lower, upper - medians),
        fmt="o",
        color=BLUE,
        ecolor=BLUE,
        capsize=3.0,
        elinewidth=1.7,
        markerfacecolor="white",
        markeredgewidth=1.5,
        label="n=10; median, descriptive 5–95%",
    )
    axes[1, 0].axvline(1.0, color=INK, ls="--", lw=1.1)
    axes[1, 0].set_yticks(recovery_y, parameter_labels)
    axes[1, 0].invert_yaxis()
    axes[1, 0].set_xlabel("estimate / generating value")
    axes[1, 0].set_xlim(
        min(0.78, float(lower.min() - 0.03)),
        max(1.22, float(upper.max() + 0.03)),
    )
    _opaque_legend(
        axes[1, 0],
        loc="lower right",
        bbox_to_anchor=(1.0, 1.01),
        borderaxespad=0.0,
    )
    _quiet_axis(axes[1, 0], "C")

    conditional = discrimination["conditional_coefficient_identifiability"]
    design_names = ("electrical_design", "chemical_design")
    design_labels = (
        "$\\Delta\\Psi_m$ balance\n"
        f"rank {int(conditional['electrical_design']['rank'])}/"
        f"{int(conditional['electrical_design']['column_count'])}",
        "$Z_T\\Delta pH$ balance\n"
        f"rank {int(conditional['chemical_design']['rank'])}/"
        f"{int(conditional['chemical_design']['column_count'])}",
    )
    conditions = np.asarray(
        [
            float(conditional[name]["condition_number"])
            for name in design_names
        ]
    )
    condition_bars = axes[1, 1].bar(
        np.arange(2),
        conditions,
        color=(BLUE, ORANGE),
        width=0.58,
        edgecolor="white",
    )
    axes[1, 1].set_xticks(np.arange(2), design_labels)
    axes[1, 1].set_ylabel("conditional design condition number")
    axes[1, 1].set_ylim(0.0, max(80.0, float(conditions.max() * 1.20)))
    for bar, condition in zip(condition_bars, conditions):
        axes[1, 1].text(
            bar.get_x() + bar.get_width() / 2,
            condition + 2.0,
            f"{condition:.1f}",
            ha="center",
            va="bottom",
            color=INK,
            fontweight="bold",
            fontsize=9,
        )
    _quiet_axis(axes[1, 1], "D")

    stability_rows = []
    for fraction, first, second in zip(fractions, lambda_1, lambda_2):
        stability_rows.append(
            {
                "finite_difference_step_percent_of_state_scale": float(fraction),
                "lambda_1_modulus": float(first),
                "lambda_2_modulus": float(second),
                "saltation_lambda_1_modulus": saltation_values[0],
                "saltation_lambda_2_modulus": saltation_values[1],
                "unit_boundary": 1.0,
            }
        )
    _write_rows(artifact_dir / "Fig5A_source_data.csv", stability_rows)
    comparison_source_rows = [
        {
            "heldout_rank": int(row["heldout_rank"]),
            "controller_kind": row["controller_kind"],
            "model_label": model_labels[row["controller_kind"]],
            "fitted_parameter_count": int(row["fitted_parameter_count"]),
            "heldout_observation_count": int(row["heldout_observation_count"]),
            "total_heldout_gaussian_nll": float(
                row["total_heldout_gaussian_nll"]
            ),
            "delta_heldout_gaussian_nll": float(
                row["delta_heldout_gaussian_nll"]
            ),
            "delta_heldout_nll_per_observation": float(
                row["delta_heldout_nll_per_observation"]
            ),
            "mean_heldout_trajectory_nrmse": float(
                row["mean_heldout_trajectory_nrmse"]
            ),
            "primary_ranking_metric": (
                "held-out delta Gaussian NLL per observation"
            ),
            "secondary_metric": "mean held-out trajectory NRMSE",
        }
        for row in comparison_rows
    ]
    _write_rows(
        artifact_dir / "Fig5B_source_data.csv",
        comparison_source_rows,
    )
    _write_rows(
        artifact_dir / "Fig5C_source_data.csv",
        [
            {
                "parameter": name,
                "parameter_label": label,
                "truth": float(recovery[name]["truth"]),
                "median_estimate": float(recovery[name]["median_estimate"]),
                "replicate_quantile_05": float(
                    recovery[name]["replicate_quantile_05"]
                ),
                "replicate_quantile_95": float(
                    recovery[name]["replicate_quantile_95"]
                ),
                "median_to_truth": float(median),
                "replicate_quantile_05_to_truth": float(low),
                "replicate_quantile_95_to_truth": float(high),
            }
            for name, label, median, low, high in zip(
                parameter_order,
                parameter_labels,
                medians,
                lower,
                upper,
            )
        ],
    )
    design_rows = [
        {
            "balance": name,
            "rank": int(conditional[name]["rank"]),
            "column_count": int(conditional[name]["column_count"]),
            "condition_number": float(conditional[name]["condition_number"]),
            "root_mean_squared_residual": float(
                conditional[name]["root_mean_squared_residual"]
            ),
        }
        for name in design_names
    ]
    _write_rows(artifact_dir / "Fig5D_source_data.csv", design_rows)
    _write_rows(
        artifact_dir / "Fig5_source_data.csv",
        comparison_source_rows,
    )
    return _publish_primary(
        fig,
        "Fig5_hybrid_validation_and_discrimination.png",
        "Fig5",
    )


def figure5_hysteresis_sufficiency() -> Path:
    """Show history dependence and controller-specific measurable trajectories."""

    artifact_dir = ROOT / "artifacts"
    report = json.loads(
        (artifact_dir / "electrochemical_model_discrimination.json").read_text(
            encoding="utf-8"
        )
    )
    parameters = ElectrochemicalParameters()
    model_labels = {
        "two_threshold_relay": "two-threshold relay",
        "single_threshold_relaxation": "single threshold + relaxation",
        "memoryless_sigmoid": "memoryless sigmoid",
    }
    model_styles = {
        "two_threshold_relay": (BLUE, "-", 2.4),
        "single_threshold_relaxation": ("#6F7B86", "-.", 2.0),
        "memoryless_sigmoid": (ORANGE, "--", 2.0),
    }

    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.0), constrained_layout=True)

    # A: the defining relay loop. Within the shaded band the instantaneous
    # protonmotive force is compatible with either command state.
    sweep = sweep_hysteresis(parameters, points_per_leg=500)
    increasing = sweep["direction"] == 1
    decreasing = sweep["direction"] == -1
    delta_p_mV = 1000.0 * sweep["delta_p"]
    axes[0, 0].axvspan(
        1000.0 * parameters.hysteresis_on_v,
        1000.0 * parameters.hysteresis_off_v,
        color="#E8EDF1",
        alpha=0.9,
        zorder=0,
    )
    axes[0, 0].plot(
        delta_p_mV[increasing],
        sweep["relay"][increasing],
        color=BLUE,
        lw=2.5,
        drawstyle="steps-post",
        label=r"increasing $\Delta p$",
    )
    axes[0, 0].plot(
        delta_p_mV[decreasing],
        sweep["relay"][decreasing],
        color=ORANGE,
        lw=2.5,
        ls="--",
        drawstyle="steps-post",
        label=r"decreasing $\Delta p$",
    )
    for threshold, label, color in (
        (parameters.hysteresis_on_v, "$p_{on}$", ORANGE),
        (parameters.hysteresis_off_v, "$p_{off}$", BLUE),
    ):
        axes[0, 0].axvline(1000.0 * threshold, color=color, lw=1.2, ls=":")
        axes[0, 0].text(
            1000.0 * threshold,
            1.08,
            label,
            ha="center",
            va="bottom",
            color=color,
            fontsize=9,
        )
    axes[0, 0].annotate(
        "",
        xy=(183, 1.0),
        xytext=(164, 1.0),
        arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.6),
    )
    axes[0, 0].annotate(
        "",
        xy=(162, 0.0),
        xytext=(181, 0.0),
        arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.6),
    )
    axes[0, 0].text(
        172.5,
        0.50,
        "same $\\Delta p$\nretains either $q$",
        ha="center",
        va="center",
        fontsize=9.2,
        color=INK,
        fontweight="bold",
    )
    axes[0, 0].set(
        xlabel=r"derived protonmotive force $\Delta p$ (mV)",
        ylabel="retained ETC-source command",
        xlim=(125, 215),
        ylim=(-0.12, 1.16),
    )
    axes[0, 0].set_yticks((0, 1), ("$q=0$  low", "$q=1$  high"))
    _opaque_legend(axes[0, 0], loc="lower right", fontsize=8.0)
    _quiet_axis(axes[0, 0], "A")

    # B: constructive history dependence. Both simulations start from the same
    # continuous electrochemical state inside the band and differ only in q.
    initial_delta_p = 0.1725
    initial_delta_psi = 0.135
    initial_delta_pH = (
        initial_delta_p - initial_delta_psi
    ) / parameters.z_t_v_per_ph
    history_traces = {}
    for initial_relay in (0, 1):
        history_traces[initial_relay] = simulate_cycle(
            parameters,
            cycles=1,
            steps_per_cycle=2000,
            initial_delta_psi=initial_delta_psi,
            initial_delta_ph=initial_delta_pH,
            initial_relay=initial_relay,
        )
    axes[0, 1].axhspan(
        1000.0 * parameters.hysteresis_on_v,
        1000.0 * parameters.hysteresis_off_v,
        color="#E8EDF1",
        alpha=0.75,
        zorder=0,
    )
    for initial_relay, color, linestyle in ((0, ORANGE, "--"), (1, BLUE, "-")):
        trace = history_traces[initial_relay]
        axes[0, 1].plot(
            trace["time"],
            1000.0 * trace["delta_p"],
            color=color,
            ls=linestyle,
            lw=2.35,
            label=f"same state; initial $q={initial_relay}$",
        )
        axes[0, 1].scatter(
            trace["event_time"],
            1000.0 * trace["event_delta_p_v"],
            s=28,
            marker="o" if initial_relay else "s",
            facecolor="white",
            edgecolor=color,
            linewidth=1.3,
            zorder=4,
        )
    axes[0, 1].scatter(
        [0.0],
        [1000.0 * initial_delta_p],
        marker="*",
        s=95,
        color=INK,
        zorder=5,
        label=r"identical starting $\Delta p$",
    )
    for threshold, color in (
        (parameters.hysteresis_on_v, ORANGE),
        (parameters.hysteresis_off_v, BLUE),
    ):
        axes[0, 1].axhline(1000.0 * threshold, color=color, lw=1.0, ls=":")
    axes[0, 1].set(
        xlabel="normalized cell-cycle time",
        ylabel=r"derived $\Delta p$ (mV)",
        xlim=(0, 1),
        ylim=(150, 194),
    )
    for initial_relay, color, y_offset in ((0, ORANGE, -1.8), (1, BLUE, 1.8)):
        trace = history_traces[initial_relay]
        label_index = int(np.argmin(np.abs(trace["time"] - 0.10)))
        axes[0, 1].text(
            float(trace["time"][label_index]) + 0.015,
            1000.0 * float(trace["delta_p"][label_index]) + y_offset,
            f"$q(0)={initial_relay}$",
            color=color,
            fontsize=8.7,
            fontweight="bold",
        )
    separation_mV = 1000.0 * np.abs(
        history_traces[1]["delta_p"] - history_traces[0]["delta_p"]
    )
    separation_index = int(np.argmax(separation_mV))
    separation_time = float(history_traces[0]["time"][separation_index])
    separation_values = (
        1000.0 * float(history_traces[0]["delta_p"][separation_index]),
        1000.0 * float(history_traces[1]["delta_p"][separation_index]),
    )
    separation_low, separation_high = sorted(separation_values)
    axes[0, 1].annotate(
        "",
        xy=(separation_time, separation_high),
        xytext=(separation_time, separation_low),
        arrowprops=dict(arrowstyle="<->", color=INK, lw=1.2),
    )
    axes[0, 1].text(
        separation_time - 0.018,
        0.5 * (separation_low + separation_high),
        f"{separation_mV[separation_index]:.1f} mV",
        ha="right",
        va="center",
        fontsize=8.5,
        color=INK,
        fontweight="bold",
    )
    axes[0, 1].text(
        0.018,
        173.4,
        "same $\\Delta p_0$",
        ha="left",
        va="bottom",
        fontsize=8.2,
        color=INK,
    )
    _quiet_axis(axes[0, 1], "B")

    # C-D: refitted controller families make distinct held-out predictions in
    # the two quantities that an experiment would need to calibrate.
    protocol = "heldout_source_triangle"
    truth = simulate_competitor(
        parameters,
        controller_kind="two_threshold_relay",
        protocol=protocol,
        cycles=5,
        steps_per_cycle=512,
        max_internal_step=1.0 / 128.0,
        relative_tolerance=1e-11,
        absolute_tolerance=1e-13,
    )
    candidates = {}
    for kind in model_labels:
        fit = report["controller_fits"][kind]
        fitted_plant = replace(
            parameters,
            **{
                name: float(value)
                for name, value in fit["fitted_plant_parameters"].items()
            },
        )
        candidates[kind] = simulate_competitor(
            fitted_plant,
            controller_kind=kind,
            controller_settings=ControllerSettings(**fit["settings"]),
            protocol=protocol,
            cycles=5,
            steps_per_cycle=192,
            max_internal_step=1.0 / 64.0,
            relative_tolerance=1e-9,
            absolute_tolerance=1e-11,
        )

    sample_time = np.linspace(1.0, 5.0, 32)
    clean_psi = np.interp(sample_time, truth["time"], truth["delta_psi"])
    clean_pH = np.interp(sample_time, truth["time"], truth["delta_pH"])
    rng = np.random.default_rng(20260801)
    noise = rng.normal(
        0.0,
        np.concatenate((np.full(32, 0.002), np.full(32, 0.02))),
    )
    observed_psi = clean_psi + noise[:32]
    observed_pH = clean_pH + noise[32:]

    for axis, variable, scale, observed, ylabel, panel in (
        (axes[1, 0], "delta_psi", 1000.0, observed_psi, r"$\Delta\Psi_m$ (mV)", "C"),
        (axes[1, 1], "delta_pH", 1.0, observed_pH, r"$\Delta pH$ (pH units)", "D"),
    ):
        axis.axvspan(2.0, 5.0, color="#EEF1F4", alpha=0.7, zorder=0)
        for kind in model_labels:
            color, linestyle, width = model_styles[kind]
            trace = candidates[kind]
            mask = trace["time"] >= 1.0
            axis.plot(
                trace["time"][mask],
                scale * trace[variable][mask],
                color=color,
                ls=linestyle,
                lw=width,
                label=model_labels[kind],
            )
        axis.scatter(
            sample_time,
            scale * observed,
            s=18,
            facecolor="white",
            edgecolor=INK,
            linewidth=0.8,
            alpha=0.9,
            zorder=5,
            label="synthetic observations",
        )
        axis.text(
            3.5,
            1.02,
            "held-out source decrease then recovery",
            transform=axis.get_xaxis_transform(),
            ha="center",
            va="top",
            color=MUTED,
            fontsize=8.3,
        )
        axis.set(xlabel="normalized time (cycles)", ylabel=ylabel, xlim=(1, 5))
        _quiet_axis(axis, panel)
    _opaque_legend(
        axes[1, 0],
        loc="upper center",
        bbox_to_anchor=(1.03, 1.19),
        ncol=2,
        fontsize=7.8,
    )

    panel_a_rows = [
        {
            "delta_p_mV": float(value),
            "sweep_direction": "increasing" if direction == 1 else "decreasing",
            "relay_command": int(command),
            "p_on_mV": 1000.0 * parameters.hysteresis_on_v,
            "p_off_mV": 1000.0 * parameters.hysteresis_off_v,
        }
        for value, direction, command in zip(
            delta_p_mV,
            sweep["direction"],
            sweep["relay"],
            strict=True,
        )
    ]
    panel_b_rows = []
    for initial_relay, trace in history_traces.items():
        for index in range(len(trace["time"])):
            panel_b_rows.append(
                {
                    "time_cycles": float(trace["time"][index]),
                    "initial_relay": int(initial_relay),
                    "relay_command": int(trace["relay"][index]),
                    "delta_psi_mV": 1000.0 * float(trace["delta_psi"][index]),
                    "delta_pH": float(trace["delta_pH"][index]),
                    "delta_p_mV": 1000.0 * float(trace["delta_p"][index]),
                }
            )
    sampled_predictions = {
        kind: {
            variable: np.interp(sample_time, trace["time"], trace[variable])
            for variable in ("delta_psi", "delta_pH")
        }
        for kind, trace in candidates.items()
    }
    panel_c_rows = []
    panel_d_rows = []
    for index, time_value in enumerate(sample_time):
        common = {
            "time_cycles": float(time_value),
            "protocol": protocol,
            "synthetic_truth": "nominal two-threshold relay",
        }
        panel_c_rows.append(
            {
                **common,
                "observed_delta_psi_mV": 1000.0 * float(observed_psi[index]),
                "true_delta_psi_mV": 1000.0 * float(clean_psi[index]),
                **{
                    f"{kind}_prediction_mV": 1000.0
                    * float(sampled_predictions[kind]["delta_psi"][index])
                    for kind in model_labels
                },
            }
        )
        panel_d_rows.append(
            {
                **common,
                "observed_delta_pH": float(observed_pH[index]),
                "true_delta_pH": float(clean_pH[index]),
                **{
                    f"{kind}_prediction": float(
                        sampled_predictions[kind]["delta_pH"][index]
                    )
                    for kind in model_labels
                },
            }
        )
    _write_rows(artifact_dir / "Fig5A_source_data.csv", panel_a_rows)
    _write_rows(artifact_dir / "Fig5B_source_data.csv", panel_b_rows)
    _write_rows(artifact_dir / "Fig5C_source_data.csv", panel_c_rows)
    _write_rows(artifact_dir / "Fig5D_source_data.csv", panel_d_rows)
    combined_rows = []
    for row in panel_a_rows:
        combined_rows.append({"panel": "A", **row})
    for row in panel_b_rows:
        combined_rows.append({"panel": "B", **row})
    for row in panel_c_rows:
        combined_rows.append({"panel": "C", **row})
    for row in panel_d_rows:
        combined_rows.append({"panel": "D", **row})
    _write_rows(artifact_dir / "Fig5_source_data.csv", combined_rows)

    return _publish_primary(
        fig,
        "Fig5_hysteresis_sufficiency.png",
        "Fig5",
    )


def publish_figure2() -> Path:
    """Render Figure 2 once and publish byte-identical canonical PNG copies."""

    fig2_render = figure2_proposal()
    fig2_targets = (
        ROOT / "figures" / "reference" / "Fig2_reference.png",
        ROOT / "figures" / "reference" / "Fig2_reference_minimal.png",
        ROOT / "figures" / "fig02_control_architecture_revised.png",
        ROOT / "manuscript" / "figures" / "fig02_control_architecture_revised.png",
        PLOS_OUT / "Fig2.png",
    )
    for target in fig2_targets:
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(fig2_render, target)
    with Image.open(fig2_render) as source:
        prepared = source.convert("RGB")
        prepared.thumbnail((2250, 2625), Image.Resampling.LANCZOS)
        prepared.save(
            PLOS_OUT / "Fig2.tif",
            format="TIFF",
            dpi=(300, 300),
            compression="tiff_lzw",
        )
    return fig2_targets[1]


def main() -> dict[str, str]:
    """Regenerate the active fast-model figures and canonical Figure 2 copies."""

    outputs = {
        "Fig2": publish_figure2(),
        "Fig3": figure3_primary(),
        "Fig4": figure4_primary(),
        "Fig5": figure5_hysteresis_sufficiency(),
    }
    return {key: str(value) for key, value in outputs.items()}


if __name__ == "__main__":
    main()
