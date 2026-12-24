"""Generate publication-grade figures (Figs. 2-5) for the minimal electrochemical model."""

from __future__ import annotations

import csv
import json
import shutil
import sys
from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Patch
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.electrochemical_model_discrimination import (  # noqa: E402
    ControllerSettings,
    simulate_competitor,
)
from src.electrochemical_hysteresis import (  # noqa: E402
    ElectrochemicalParameters,
    PHASE_NAMES,
    simulate_cycle,
    sweep_hysteresis,
)


OUT = ROOT / "figures" / "electrochemical_replan"
PLOS_OUT = ROOT / "manuscript" / "plos_figures"
SREP_OUT = ROOT / "figures" / "scientific_reports"

DPI = 300
MAX_WIDTH_PX = int(round(178.0 / 25.4 * DPI))  # <= 180 mm at 300 DPI
MAX_HEIGHT_PX = 2625

GREEN = "#176B3A"
GREEN_LIGHT = "#EAF4EC"
BLUE = "#1557A0"
BLUE_LIGHT = "#EDF4FD"
ORANGE = "#D95F0E"
ORANGE_LIGHT = "#FFF2E9"
RED = "#B3261E"
PURPLE = "#6A3D9A"
INK = "#17212B"
MUTED = "#52606D"
GRAY_LIGHT = "#F5F7F8"
GRAY = "#9AA5B1"
PHASE_COLORS = ("#176B3A", "#238C7E", "#D9901A", "#C6532D")
PHASE_SHADES = ("#EAF4EC", "#E8F5F3", "#FFF5DF", "#FCECE6")
PHASE_BOUNDS = (0.0, 0.25, 0.40, 0.80, 1.0)


def _apply_pub_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.0,
            "axes.labelsize": 8.4,
            "xtick.labelsize": 7.6,
            "ytick.labelsize": 7.6,
        }
    )


def _box(
    ax: plt.Axes,
    xy: tuple[float, float],
    width: float,
    height: float,
    *,
    face: str,
    edge: str,
    radius: float = 0.018,
    linewidth: float = 1.4,
    zorder: int = 1,
) -> FancyBboxPatch:
    patch = FancyBboxPatch(
        xy,
        width,
        height,
        boxstyle=f"round,pad=0.010,rounding_size={radius}",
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
    width: float = 1.4,
    style: str = "-|>",
    mutation: float = 11.5,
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
    size: float = 7.6,
    color: str = INK,
    weight: str = "normal",
    ha: str = "center",
    va: str = "center",
    linespacing: float = 1.24,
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


def _export_rgb(
    source: Path,
    *,
    png_targets: tuple[Path, ...] = (),
    tiff_targets: tuple[Path, ...] = (),
    normalize_source: bool = False,
) -> Path:
    """Convert rendered figure to 300-DPI RGB within <=180 mm width and write targets."""

    with Image.open(source) as raw:
        rgb = raw.convert("RGB")
        if rgb.width > MAX_WIDTH_PX or rgb.height > MAX_HEIGHT_PX:
            rgb.thumbnail((MAX_WIDTH_PX, MAX_HEIGHT_PX), Image.Resampling.LANCZOS)
        if normalize_source:
            rgb.save(source, format="PNG", dpi=(DPI, DPI))
        for target in png_targets:
            target.parent.mkdir(parents=True, exist_ok=True)
            if normalize_source:
                shutil.copy2(source, target)
            else:
                rgb.save(target, format="PNG", dpi=(DPI, DPI))
        for target in tiff_targets:
            target.parent.mkdir(parents=True, exist_ok=True)
            rgb.save(
                target,
                format="TIFF",
                dpi=(DPI, DPI),
                compression="tiff_lzw",
            )
    return source


def _save(fig: plt.Figure, name: str, *, tight: bool = False) -> Path:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / name
    if tight:
        fig.savefig(path, dpi=DPI, facecolor="white", bbox_inches="tight", pad_inches=0.04)
    else:
        fig.savefig(path, dpi=DPI, facecolor="white")
    plt.close(fig)
    _export_rgb(path, normalize_source=True)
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
            alpha=0.40,
            linewidth=0,
            zorder=0,
        )
        axis.axvline(start, color="#D2D8DD", lw=0.7, zorder=1)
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
                fontsize=8.6,
            )
    axis.axvline(1.0, color="#D2D8DD", lw=0.7, zorder=1)


def _panel_label(axis: plt.Axes, label: str, *, x: float = -0.10, y: float = 1.03) -> None:
    axis.text(
        x,
        y,
        label,
        transform=axis.transAxes,
        fontsize=11.0,
        fontweight="bold",
        ha="left",
        va="bottom",
        color=INK,
        clip_on=False,
    )


def _draw_capacitor(
    ax: plt.Axes, x: float, y_top: float, y_bottom: float, label: str
) -> None:
    midpoint = 0.5 * (y_top + y_bottom)
    upper_plate = midpoint + 0.015
    lower_plate = midpoint - 0.015
    ax.plot([x, x], [y_top, upper_plate], transform=ax.transAxes, color=BLUE, lw=1.6)
    ax.plot(
        [x - 0.019, x + 0.019],
        [upper_plate, upper_plate],
        transform=ax.transAxes,
        color=BLUE,
        lw=2.4,
    )
    ax.plot(
        [x - 0.019, x + 0.019],
        [lower_plate, lower_plate],
        transform=ax.transAxes,
        color=BLUE,
        lw=2.4,
    )
    ax.plot([x, x], [lower_plate, y_bottom], transform=ax.transAxes, color=BLUE, lw=1.6)
    _text(ax, x + 0.030, midpoint, label, size=7.1, color=BLUE, ha="left")


def _draw_resistor(
    ax: plt.Axes,
    x: float,
    y_top: float,
    y_bottom: float,
    label: str,
    color: str,
) -> None:
    midpoint = 0.5 * (y_top + y_bottom)
    resistor_top = y_top - 0.022
    resistor_bottom = y_bottom + 0.022
    ys = np.linspace(resistor_top, resistor_bottom, 9)
    xs = np.array([0, -1, 1, -1, 1, -1, 1, -1, 0], dtype=float) * 0.010 + x
    ax.plot([x, x], [y_top, resistor_top], transform=ax.transAxes, color=color, lw=1.6)
    ax.plot(xs, ys, transform=ax.transAxes, color=color, lw=1.6)
    ax.plot(
        [x, x], [resistor_bottom, y_bottom], transform=ax.transAxes, color=color, lw=1.6
    )
    _text(ax, x + 0.021, midpoint, label, size=7.2, color=color, ha="left")


def figure2_proposal() -> Path:
    """Render title-free Figure 2 with dimensional j_leak, clean feedback arrow, and sentence case."""

    _apply_pub_style()
    # 178 mm x 102 mm -> 7.00 in x 4.02 in -> 2100 x 1206 px at 300 DPI
    fig = plt.figure(figsize=(7.00, 4.02), dpi=DPI, facecolor="white")
    ax = fig.add_axes((0.0, 0.0, 1.0, 1.0))
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.set_axis_off()

    # Top row: three conceptual modules (sentence-case headings)
    _box(
        ax,
        (0.020, 0.715),
        0.285,
        0.255,
        face=GREEN_LIGHT,
        edge=GREEN,
        radius=0.018,
        linewidth=1.5,
    )
    _text(ax, 0.162, 0.936, "Cell-cycle program", size=8.8, color=GREEN, weight="bold")
    _text(ax, 0.162, 0.884, r"$c(t):\ \mathrm{G1} \rightarrow \mathrm{G1/S} \rightarrow \mathrm{S/G2} \rightarrow \mathrm{M}$", size=7.1)
    _text(
        ax,
        0.162,
        0.828,
        "fusion-biased → hyperfusion\n→ fission → partitioning",
        size=6.2,
        color=MUTED,
        linespacing=1.15,
    )
    _text(
        ax,
        0.162,
        0.770,
        r"$s_c(t)$: prescribed ETC-source-gain factor",
        size=6.3,
        color=GREEN,
    )
    _text(
        ax,
        0.162,
        0.734,
        r"$D_c(t)$: prescribed ATP-linked return load",
        size=6.3,
        color=GREEN,
    )

    _box(
        ax,
        (0.348, 0.715),
        0.294,
        0.255,
        face=ORANGE_LIGHT,
        edge=ORANGE,
        radius=0.018,
        linewidth=1.5,
    )
    _text(ax, 0.495, 0.934, "Hysteretic controller", size=8.8, color=ORANGE, weight="bold")
    _text(
        ax,
        0.495,
        0.876,
        r"$q\in\{0,1\}$ commands regulated ETC term;"
        "\n"
        r"fixed $b_0=0.05$ residual-source term",
        size=6.6,
        linespacing=1.18,
    )
    _text(ax, 0.495, 0.812, r"$q^{+} = 1$ if $q = 0$ and $\Delta p \leq p_{\mathrm{on}}$", size=7.1)
    _text(ax, 0.495, 0.770, r"$q^{+} = 0$ if $q = 1$ and $\Delta p \geq p_{\mathrm{off}}$", size=7.1)
    _text(ax, 0.495, 0.733, r"$q^{+} = q$ otherwise", size=6.8, color=MUTED)

    _box(
        ax,
        (0.684, 0.715),
        0.296,
        0.255,
        face=GRAY_LIGHT,
        edge=MUTED,
        radius=0.018,
        linewidth=1.5,
    )
    _text(
        ax,
        0.832,
        0.934,
        "Observables and derived PMF",
        size=8.4,
        color=MUTED,
        weight="bold",
    )
    _text(ax, 0.832, 0.872, r"$\Delta\Psi_m$: positive potential magnitude", size=7.1)
    _text(
        ax,
        0.832,
        0.818,
        r"$\Delta\mathrm{pH}$: matrix-minus-IMS pH difference",
        size=6.7,
    )
    _text(ax, 0.832, 0.764, r"$\Delta p$: derived inward PMF magnitude", size=7.0)

    # Plant container (lowered slightly to give generous whitespace for inter-module arrows)
    _box(
        ax,
        (0.032, 0.255),
        0.936,
        0.345,
        face=BLUE_LIGHT,
        edge=BLUE,
        radius=0.022,
        linewidth=1.6,
    )
    _text(
        ax,
        0.500,
        0.562,
        "Reduced inner-membrane electrochemical model",
        size=9.2,
        color=BLUE,
        weight="bold",
    )

    # Explicit causal arrows with generous whitespace and zero collisions
    _arrow(ax, (0.162, 0.703), (0.162, 0.613), color=GREEN, width=1.6)
    _text(ax, 0.128, 0.658, r"$s_c,\ D_c$", size=7.2, color=GREEN)

    _arrow(ax, (0.495, 0.703), (0.495, 0.613), color=ORANGE, width=1.6)
    _text(ax, 0.474, 0.658, r"$q$", size=7.5, color=ORANGE, weight="bold")

    _arrow(ax, (0.832, 0.613), (0.832, 0.703), color=BLUE, width=1.6)
    _text(ax, 0.892, 0.658, r"$\Delta\Psi_m,\ \Delta\mathrm{pH}$", size=7.1, color=BLUE)

    # Curved PMF feedback arrow from Observables to Hysteretic controller;
    # label placed cleanly below the curve apex with clear separation from both arrow and plant box.
    _arrow(
        ax,
        (0.735, 0.703),
        (0.592, 0.703),
        color=ORANGE,
        width=1.45,
        mutation=10.5,
        connection="arc3,rad=-0.24",
    )
    _text(
        ax,
        0.664,
        0.635,
        r"$\Delta p$ feedback",
        size=7.2,
        color=ORANGE,
        weight="bold",
    )

    # Inner-membrane equivalent circuit
    y_top, y_bottom = 0.495, 0.335
    ax.plot([0.088, 0.778], [y_top, y_top], transform=ax.transAxes, color=BLUE, lw=1.7)
    ax.plot(
        [0.088, 0.778],
        [y_bottom, y_bottom],
        transform=ax.transAxes,
        color=BLUE,
        lw=1.7,
    )
    source = Circle(
        (0.135, 0.415),
        0.042,
        transform=ax.transAxes,
        facecolor="white",
        edgecolor=GREEN,
        lw=1.6,
        zorder=2,
    )
    ax.add_patch(source)
    _arrow(ax, (0.135, 0.382), (0.135, 0.452), color=GREEN, width=1.4, mutation=9.5)
    _text(
        ax,
        0.135,
        0.292,
        r"$j_{\mathrm{pump}}(q, s_c, \Delta p;\, b_0)$",
        size=7.2,
        color=GREEN,
    )
    _draw_capacitor(
        ax,
        0.285,
        y_top,
        y_bottom,
        "$\u03c4_\\Psi$\neffective time",
    )
    _draw_resistor(
        ax,
        0.440,
        y_top,
        y_bottom,
        r"$j_{\mathrm{ATP}}(\Delta p, D_c)$",
        ORANGE,
    )
    # Dimensionally consistent leak flux including / V_0
    _draw_resistor(
        ax,
        0.618,
        y_top,
        y_bottom,
        r"$j_{\mathrm{leak}} = g_L \Delta p / V_0$",
        RED,
    )
    _arrow(ax, (0.785, 0.415), (0.822, 0.415), color=BLUE, width=1.35, mutation=9.5)
    _text(
        ax,
        0.892,
        0.415,
        "Chemical balance\n" + r"$Z_T \Delta\mathrm{pH},\ \tau_H$",
        size=7.1,
        color=BLUE,
        weight="bold",
    )

    # Governing equations panel
    _box(
        ax,
        (0.020, 0.022),
        0.960,
        0.188,
        face="white",
        edge=GRAY,
        radius=0.014,
        linewidth=1.0,
    )
    equations = (
        r"$V_0 = 1\,\mathrm{V},\quad Z_T = 2.303RT/F,\quad \Delta p = \Delta\Psi_m + Z_T\Delta\mathrm{pH}$",
        r"$b_0 = 0.05,\quad j_{\mathrm{pump}} = [b_0 + (1-b_0)q(1+k_c s_c)]$"
        "\n"
        r"$\times\,[1 - \Delta p / \Delta p_{\mathrm{rev}}]_+$",
        r"$j_{\mathrm{return}} = (g_{\mathrm{ATP}} D_c + g_L)\Delta p / V_0$",
        r"$e_\Psi = \Delta\Psi_m / \Delta p,\quad e_H = Z_T\Delta\mathrm{pH} / \Delta p$",
        r"$\tau_\Psi \frac{d\Delta\Psi_m}{dt} = V_0 (f_\Psi j_{\mathrm{pump}} - e_\Psi j_{\mathrm{return}})$",
        r"$\tau_H Z_T \frac{d\Delta\mathrm{pH}}{dt} = V_0 [(1 - f_\Psi) j_{\mathrm{pump}} - e_H j_{\mathrm{return}}]$",
    )
    positions = (
        (0.195, 0.158),
        (0.515, 0.158),
        (0.830, 0.158),
        (0.195, 0.074),
        (0.515, 0.074),
        (0.830, 0.074),
    )
    equation_sizes = (6.8, 6.2, 6.8, 6.8, 6.8, 6.8)
    for (x, y), equation, size in zip(
        positions, equations, equation_sizes, strict=True
    ):
        _text(ax, x, y, equation, size=size)
    return _save(fig, "Fig2_minimal_electrochemical_control_proposal.png")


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
    """Save a primary figure and publish 300-DPI RGB copies to Scientific Reports and PLOS."""

    draft = _save(fig, draft_name)
    _export_rgb(
        draft,
        png_targets=(PLOS_OUT / f"{label}.png", SREP_OUT / f"{label}.png"),
        tiff_targets=(PLOS_OUT / f"{label}.tif", SREP_OUT / f"{label}.tiff"),
        normalize_source=True,
    )
    return draft


def _opaque_legend(axis: plt.Axes, **kwargs):
    defaults = {
        "frameon": True,
        "facecolor": "white",
        "framealpha": 1.0,
        "edgecolor": "#D0D7DE",
        "fontsize": 7.2,
    }
    defaults.update(kwargs)
    legend = axis.legend(**defaults)
    legend.get_frame().set_linewidth(0.7)
    return legend


def _quiet_axis(
    axis: plt.Axes, panel: str, *, label_x: float = -0.10, label_y: float = 1.03
) -> None:
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", color="#D7DDE2", alpha=0.55, lw=0.6)
    _panel_label(axis, panel, x=label_x, y=label_y)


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


def figure3_primary(*, write_source_data: bool = True) -> Path:
    """Event-resolved nominal orbit with bold lowercase a-d panels and no t=1 wrap artifact."""

    _apply_pub_style()
    trace, _ = _read_cycle_trace()
    events = _read_event_itinerary()
    parameters = ElectrochemicalParameters()
    time = trace["cycle_coordinate"]
    # Exclude the wrapped endpoint t=1.0 when plotting piecewise-constant phase inputs
    # and j_pump so panels a and d do not draw a vertical jump along the right edge.
    plot_mask = time < 1.0 - 1e-12
    t_plot = time[plot_mask]

    fig, axes = plt.subplots(
        4,
        1,
        figsize=(6.93, 5.20),
        sharex=True,
        constrained_layout=True,
        gridspec_kw={"height_ratios": (0.85, 1.0, 1.0, 0.84)},
    )

    axes[0].plot(
        t_plot,
        trace["etc_source_gain"][plot_mask],
        color=GREEN,
        lw=1.8,
        label=r"$s_c$",
    )
    axes[0].plot(
        t_plot,
        trace["atp_return_load"][plot_mask],
        color=ORANGE,
        lw=1.6,
        ls="--",
        label=r"$D_c$",
    )
    axes[0].set_ylabel("Imposed\nfactor")
    axes[0].set_ylim(0.05, 1.10)
    _opaque_legend(axes[0], loc="upper right", ncol=2)

    axes[1].plot(
        t_plot,
        1000.0 * trace["delta_psi"][plot_mask],
        color=BLUE,
        lw=1.8,
        label=r"$\Delta\Psi_m$",
    )
    axes[1].set_ylabel(r"$\Delta\Psi_m$ (mV)", color=BLUE)
    axes[1].tick_params(axis="y", labelcolor=BLUE)
    pH_axis = axes[1].twinx()
    pH_axis.plot(
        t_plot,
        trace["delta_pH"][plot_mask],
        color=PURPLE,
        lw=1.6,
        label=r"$\Delta\mathrm{pH}$",
    )
    pH_axis.set_ylabel(r"$\Delta\mathrm{pH}$ (pH units)", color=PURPLE)
    pH_axis.tick_params(axis="y", labelcolor=PURPLE)
    pH_axis.spines["top"].set_visible(False)
    leg1 = axes[1].legend(
        handles=[
            Line2D([], [], color=BLUE, lw=1.8, label=r"$\Delta\Psi_m$"),
            Line2D([], [], color=PURPLE, lw=1.6, label=r"$\Delta\mathrm{pH}$"),
        ],
        loc="upper right",
        ncol=2,
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="#D0D7DE",
        fontsize=7.2,
    )
    leg1.get_frame().set_linewidth(0.7)

    axes[2].plot(
        t_plot,
        1000.0 * trace["delta_p"][plot_mask],
        color=INK,
        lw=1.9,
        label=r"$\Delta p$",
    )
    threshold_handles = []
    for value, color, label in (
        (parameters.hysteresis_on_v, ORANGE, r"$p_{\mathrm{on}}$"),
        (parameters.hysteresis_off_v, RED, r"$p_{\mathrm{off}}$"),
    ):
        axes[2].axhline(1000.0 * value, color=color, lw=1.0, ls="--")
        threshold_handles.append(
            Line2D([], [], color=color, lw=1.0, ls="--", label=label)
        )
    event_handles = []
    for event in events:
        color = RED if event["direction"] == "rising_off" else ORANGE
        marker = "v" if event["direction"] == "rising_off" else "^"
        label = (
            r"$q:1\rightarrow 0$"
            if event["direction"] == "rising_off"
            else r"$q:0\rightarrow 1$"
        )
        for axis in (axes[1], axes[2], axes[3]):
            axis.axvline(
                float(event["time_cycles"]),
                color=color,
                lw=0.85,
                ls=":",
                alpha=0.85,
            )
        axes[2].scatter(
            [event["time_cycles"]],
            [1000.0 * float(event["delta_p_at_event_v"])],
            marker=marker,
            s=36,
            facecolor="white",
            edgecolor=color,
            linewidth=1.3,
            zorder=5,
        )
        event_handles.append(
            Line2D(
                [],
                [],
                marker=marker,
                markersize=5.5,
                markerfacecolor="white",
                markeredgecolor=color,
                color="none",
                label=label,
            )
        )
    axes[2].set_ylabel(r"$\Delta p$ (mV)")
    axes[2].set_ylim(150.0, 196.0)
    leg2 = axes[2].legend(
        handles=threshold_handles + event_handles,
        loc="upper right",
        ncol=4,
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="#D0D7DE",
        fontsize=6.9,
        columnspacing=0.9,
        handletextpad=0.4,
    )
    leg2.get_frame().set_linewidth(0.7)

    axes[3].step(
        t_plot,
        trace["relay"][plot_mask],
        where="post",
        color=ORANGE,
        lw=1.7,
        label=r"$q$",
    )
    axes[3].plot(
        t_plot,
        trace["pump_flux_equivalent"][plot_mask],
        color=GREEN,
        lw=1.55,
        label=r"$j_{\mathrm{pump}}$",
    )
    axes[3].set_ylim(-0.08, 1.12)
    axes[3].set_yticks((0, 0.5, 1.0))
    axes[3].set_ylabel("Command /\nflux equiv.")
    axes[3].set_xlabel("Normalized cell-cycle coordinate")
    _opaque_legend(axes[3], loc="upper right", ncol=2)

    for index, axis in enumerate(axes):
        _add_phase_context(axis, show_labels=index == 0)
        axis.set_xlim(0.0, 1.0)
        _quiet_axis(axis, chr(ord("a") + index), label_x=-0.095, label_y=1.04)

    if write_source_data:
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
        _write_rows(ROOT / "artifacts" / "Fig3_event_source_data.csv", events)
    return _publish_primary(
        fig,
        "Fig3_cycle_charge_discharge_draft.png",
        "Fig3",
    )


def figure4_primary(*, write_source_data: bool = True) -> Path:
    """Phase-resolved nominal outputs (a-d) and Phase 2 perturbation / P2(1:2) response (e-f)."""

    _apply_pub_style()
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

    with (ROOT / "artifacts" / "electrochemical_perturbation_scenarios.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        pert_rows = list(csv.DictReader(stream))

    fig = plt.figure(figsize=(7.00, 5.25), constrained_layout=True)
    outer = fig.add_gridspec(2, 1, height_ratios=(1.0, 1.06), hspace=0.14)
    top_grid = outer[0].subgridspec(1, 4, width_ratios=(1.0, 1.0, 1.0, 1.18), wspace=0.16)
    bot_grid = outer[1].subgridspec(1, 2, width_ratios=(1.22, 1.0), wspace=0.16)

    top_axes = [fig.add_subplot(top_grid[0, i]) for i in range(4)]
    ax_pert = fig.add_subplot(bot_grid[0, 0])
    ax_p2 = fig.add_subplot(bot_grid[0, 1])

    specifications = (
        (psi, r"$\Delta\Psi_m$ (mV)", "{:.1f}"),
        (pH, r"$\Delta\mathrm{pH}$ (pH units)", "{:.3f}"),
        (pmf, r"Derived $\Delta p$ (mV)", "{:.1f}"),
    )
    markers = ("o", "s", "D", "^")
    for panel, (axis, specification) in enumerate(zip(top_axes[:3], specifications)):
        (means, minima, maxima), ylabel, number_format = specification
        for i in positions:
            axis.errorbar(
                i,
                means[i],
                yerr=[[means[i] - minima[i]], [maxima[i] - means[i]]],
                fmt=markers[i],
                ms=5.0,
                color=PHASE_COLORS[i],
                ecolor=PHASE_COLORS[i],
                elinewidth=1.4,
                capsize=2.8,
                capthick=1.1,
                zorder=3,
            )
            # Offset label left on rightmost phase M so it stays cleanly inside panel
            dx_pt = -5 if i == 3 else 4.5
            ha = "right" if i == 3 else "left"
            axis.annotate(
                number_format.format(means[i]),
                (i, means[i]),
                xytext=(dx_pt, 0),
                textcoords="offset points",
                ha=ha,
                va="center",
                color=PHASE_COLORS[i],
                fontsize=6.7,
                fontweight="bold",
            )
        span = float(maxima.max() - minima.min())
        pad = max(0.14 * span, 1e-6)
        axis.set_ylim(float(minima.min() - pad), float(maxima.max() + pad))
        axis.set_xlim(-0.55, 3.55)
        axis.set_ylabel(ylabel)
        axis.set_xticks(positions, PHASE_NAMES)
        for tick, color in zip(axis.get_xticklabels(), PHASE_COLORS):
            tick.set_color(color)
            tick.set_fontweight("bold")
            tick.set_fontsize(5.2)
        _quiet_axis(axis, chr(ord("a") + panel), label_x=-0.28, label_y=1.04)

    leg_a = top_axes[0].legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                markersize=4.5,
                color=INK,
                markerfacecolor="white",
                lw=1.2,
                label="Mean; min–max",
            )
        ],
        loc="lower left",
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="#D0D7DE",
        fontsize=5.2,
        handlelength=1.2,
        borderpad=0.3,
    )
    leg_a.get_frame().set_linewidth(0.6)

    # Panel d: side-by-side non-colliding bars (q=1 %) and shifted flux markers (mean j_pump)
    bar_x = positions - 0.16
    flux_x = positions + 0.17
    bars = top_axes[3].bar(
        bar_x,
        command_duty,
        color=PHASE_COLORS,
        width=0.34,
        alpha=0.86,
        edgecolor="white",
        linewidth=0.6,
        zorder=2,
    )
    top_axes[3].set_ylim(0.0, 155.0)
    top_axes[3].set_yticks(range(0, 101, 20))
    top_axes[3].set_xlim(-0.58, 3.58)
    top_axes[3].set_ylabel(r"$q=1$ fraction (%)")
    top_axes[3].set_xticks(positions, PHASE_NAMES)
    for tick, color in zip(top_axes[3].get_xticklabels(), PHASE_COLORS):
        tick.set_color(color)
        tick.set_fontweight("bold")
        tick.set_fontsize(5.2)

    for idx, (bar, duty) in enumerate(zip(bars, command_duty)):
        cx = bar.get_x() + bar.get_width() / 2.0
        if duty >= 35.0:
            # Place tall-bar labels vertically centered inside the bar so they
            # stay completely clear of the mean j_pump trajectory and markers.
            top_axes[3].text(
                cx,
                0.5 * duty,
                f"{duty:.1f}",
                ha="center",
                va="center",
                rotation=90,
                fontsize=5.0,
                fontweight="bold",
                color="white",
                zorder=5,
            )
        else:
            top_axes[3].text(
                cx - 0.04,
                duty + 2.8,
                f"{duty:.1f}",
                ha="center",
                va="bottom",
                fontsize=6.3,
                fontweight="bold",
                color=INK,
                zorder=5,
            )

    flux_axis = top_axes[3].twinx()
    flux_axis.plot(
        flux_x,
        pump_mean,
        color=INK,
        marker="o",
        markersize=4.6,
        markerfacecolor="white",
        markeredgecolor=GREEN,
        markeredgewidth=1.4,
        lw=1.35,
        zorder=4,
    )
    flux_axis.set_ylim(-0.02, 0.46)
    flux_axis.set_yticks(np.arange(0.0, 0.36, 0.05))
    flux_axis.set_ylabel(r"Mean $j_{\mathrm{pump}}$", color=GREEN)
    flux_axis.tick_params(axis="y", labelcolor=GREEN)
    flux_axis.spines["top"].set_visible(False)
    leg_d = top_axes[3].legend(
        handles=[
            Patch(facecolor=GRAY, alpha=0.84, label=r"$q=1$ (%)"),
            Line2D(
                [],
                [],
                color=INK,
                marker="o",
                markersize=4.5,
                markerfacecolor="white",
                markeredgecolor=GREEN,
                markeredgewidth=1.3,
                lw=1.3,
                label=r"Mean $j_{\mathrm{pump}}$",
            ),
        ],
        loc="upper right",
        frameon=True,
        facecolor="white",
        framealpha=1.0,
        edgecolor="#D0D7DE",
        fontsize=6.4,
        borderpad=0.3,
        handlelength=1.4,
    )
    leg_d.get_frame().set_linewidth(0.6)
    _quiet_axis(top_axes[3], "d", label_x=-0.24, label_y=1.04)

    # Panel e: Phase 2 perturbation scenarios (full-orbit duty, sw/cyc, <Delta p>, <j_pump>)
    scenario_meta = {
        "nominal": ("Nominal", INK),
        "proton_leak_1.8x": ("Leak\n1.8×", RED),
        "atp_linked_return_1.3x": ("ATP load\n1.3×", PURPLE),
        "etc_source_0.6x": ("ETC 0.6×\nP2 (1:2)", ORANGE),
        "etc_source_0.3x": ("ETC 0.3×\n(locked)", BLUE),
    }
    x_pert = np.arange(len(pert_rows))
    duties_pert = [100.0 * float(r["duty_fraction"]) for r in pert_rows]
    colors_pert = [scenario_meta[r["scenario"]][1] for r in pert_rows]
    labels_pert = [scenario_meta[r["scenario"]][0] for r in pert_rows]

    pert_bars = ax_pert.bar(
        x_pert,
        duties_pert,
        width=0.58,
        color=colors_pert,
        alpha=0.85,
        edgecolor="white",
        linewidth=0.7,
        zorder=2,
    )
    # Highlight the period-2 subharmonic bar with a clean dark-orange outline
    pert_bars[3].set_edgecolor(INK)
    pert_bars[3].set_linewidth(1.2)

    for idx, (bar, row) in enumerate(zip(pert_bars, pert_rows, strict=True)):
        duty_pct = 100.0 * float(row["duty_fraction"])
        sw_cyc = float(row["switches_per_cycle"])
        mean_dp = float(row["mean_delta_p_mV"])
        mean_jp = float(row["mean_pump_flux_equivalent"])
        period_k = int(row["detected_period_cycles"])
        cx = bar.get_x() + bar.get_width() / 2.0
        if period_k == 2:
            annot = (
                f"P2 (1:2), k=2\n"
                f"{duty_pct:.1f}% | {sw_cyc:.1f} sw/c\n"
                f"{mean_dp:.2f} mV | {mean_jp:.4f}"
            )
            ax_pert.text(
                cx - 0.08,
                duty_pct + 4.0,
                annot,
                ha="center",
                va="bottom",
                fontsize=5.8,
                fontweight="bold",
                color=ORANGE,
                bbox=dict(
                    boxstyle="round,pad=0.22",
                    facecolor=ORANGE_LIGHT,
                    edgecolor=ORANGE,
                    lw=0.8,
                ),
                zorder=5,
            )
        else:
            annot = f"{duty_pct:.1f}%\n{sw_cyc:.1f} sw/c\n{mean_dp:.2f} mV"
            ax_pert.text(
                cx,
                duty_pct + 2.5,
                annot,
                ha="center",
                va="bottom",
                fontsize=5.8,
                color=INK,
                zorder=5,
            )

    ax_pert.set_ylim(0.0, 134.0)
    ax_pert.set_xticks(x_pert, labels_pert)
    for tick, color in zip(ax_pert.get_xticklabels(), colors_pert):
        tick.set_color(color)
        tick.set_fontweight("bold")
        tick.set_fontsize(6.8)
    ax_pert.set_ylabel(r"Full-orbit $q=1$ duty (%)")
    _quiet_axis(ax_pert, "e", label_x=-0.14, label_y=1.04)

    # Panel f: Live 2-cycle period-2 (1:2) orbit for etc_source_0.6x vs nominal
    base = ElectrochemicalParameters()
    p2_sim = simulate_cycle(base, cycles=32, steps_per_cycle=1200, pump_scale=0.6)
    nom_sim = simulate_cycle(base, cycles=32, steps_per_cycle=1200, pump_scale=1.0)
    mask_2c = p2_sim["time"] >= 30.0 - 1e-12
    t_2c = p2_sim["time"][mask_2c] - 30.0
    dp_p2 = 1000.0 * p2_sim["delta_p"][mask_2c]
    dp_nom = 1000.0 * nom_sim["delta_p"][mask_2c]

    ax_p2.axvspan(0.0, 1.0, color="#F3F6F9", alpha=0.85, zorder=0)
    ax_p2.axvspan(1.0, 2.0, color=ORANGE_LIGHT, alpha=0.55, zorder=0)
    ax_p2.axvline(1.0, color="#B8C2CC", lw=0.85, ls="-", zorder=1)
    ax_p2.axhline(155.0, color=ORANGE, lw=0.9, ls="--", zorder=1)
    ax_p2.axhline(190.0, color=RED, lw=0.9, ls="--", zorder=1)

    ax_p2.plot(t_2c, dp_nom, color=GRAY, lw=1.25, ls="--", label="Nominal P1 (1:1)", zorder=2)
    ax_p2.plot(t_2c, dp_p2, color=ORANGE, lw=1.85, label="ETC 0.6× P2 (1:2)", zorder=3)

    # Plot switching events on the 2-cycle window
    ev_t = p2_sim["event_time"]
    ev_p = 1000.0 * p2_sim["event_delta_p_v"]
    ev_mask = ev_t >= 30.0 - 1e-12
    ax_p2.scatter(
        ev_t[ev_mask] - 30.0,
        ev_p[ev_mask],
        s=30,
        facecolor="white",
        edgecolor=RED,
        linewidth=1.3,
        zorder=5,
        label="P2 switches (2 / 2 cyc)",
    )
    ax_p2.text(
        0.50,
        193.2,
        "Odd cycle: 0 sw\n(q = 1 climb)",
        ha="center",
        va="bottom",
        fontsize=6.5,
        color=MUTED,
        fontweight="bold",
    )
    ax_p2.text(
        1.50,
        193.2,
        "Even cycle: 2 sw\n(off then on)",
        ha="center",
        va="bottom",
        fontsize=6.5,
        color=ORANGE,
        fontweight="bold",
    )
    ax_p2.set_xlim(0.0, 2.0)
    ax_p2.set_ylim(131.0, 206.0)  # legend below the lower threshold
    ax_p2.set_yticks(range(150, 201, 10))
    ax_p2.set_xlabel("Two-cycle asymptotic window (cycles)")
    ax_p2.set_ylabel(r"Derived $\Delta p$ (mV)")
    _opaque_legend(
        ax_p2,
        loc="lower left",
        fontsize=6.4,
        handlelength=1.6,
        borderpad=0.3,
    )
    _quiet_axis(ax_p2, "f", label_x=-0.16, label_y=1.04)

    if write_source_data:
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


def figure5_hysteresis_sufficiency(*, write_source_data: bool = True) -> Path:
    """Hysteresis loop (a), history separation (b), blind held-out predictions (c-d),
    10/10 blind parameter recovery (e), and 3x3 cross-recovery matrix (f)."""

    _apply_pub_style()
    artifact_dir = ROOT / "artifacts"
    report = json.loads(
        (artifact_dir / "electrochemical_model_discrimination.json").read_text(
            encoding="utf-8"
        )
    )
    with (artifact_dir / "electrochemical_controller_comparison.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        comp_rows = {row["controller_kind"]: row for row in csv.DictReader(stream)}
    with (artifact_dir / "electrochemical_parameter_recovery.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        recovery_rows = list(csv.DictReader(stream))
    with (artifact_dir / "electrochemical_cross_recovery_matrix.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        cross_rows = list(csv.DictReader(stream))

    parameters = ElectrochemicalParameters()
    model_labels = {
        "two_threshold_relay": "Two-threshold relay",
        "single_threshold_relaxation": "Single threshold + relax.",
        "memoryless_sigmoid": "Memoryless sigmoid",
    }
    model_styles = {
        "two_threshold_relay": (BLUE, "-", 1.85),
        "single_threshold_relaxation": ("#6F7B86", "-.", 1.45),
        "memoryless_sigmoid": (ORANGE, "--", 1.45),
    }

    fig, axes = plt.subplots(
        3,
        2,
        figsize=(7.00, 6.85),
        constrained_layout=True,
        gridspec_kw={"height_ratios": (0.95, 1.0, 1.0)},
    )

    # a: Quasistatic relay hysteresis loop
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
        lw=2.0,
        drawstyle="steps-post",
        label=r"Increasing $\Delta p$",
    )
    axes[0, 0].plot(
        delta_p_mV[decreasing],
        sweep["relay"][decreasing],
        color=ORANGE,
        lw=2.0,
        ls="--",
        drawstyle="steps-post",
        label=r"Decreasing $\Delta p$",
    )
    # Set the threshold names beside their lines and the legend above the loop.
    for threshold, label, color, dx, ha in (
        (parameters.hysteresis_on_v, r"$p_{\mathrm{on}}$", ORANGE, -1.5, "right"),
        (parameters.hysteresis_off_v, r"$p_{\mathrm{off}}$", BLUE, 1.5, "left"),
    ):
        axes[0, 0].axvline(1000.0 * threshold, color=color, lw=1.0, ls=":")
        axes[0, 0].text(
            1000.0 * threshold + dx,
            1.07,
            label,
            ha=ha,
            va="bottom",
            color=color,
            fontsize=7.6,
            fontweight="bold",
        )
    axes[0, 0].annotate(
        "",
        xy=(184, 1.0),
        xytext=(163, 1.0),
        arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=1.3),
    )
    axes[0, 0].annotate(
        "",
        xy=(161, 0.0),
        xytext=(182, 0.0),
        arrowprops=dict(arrowstyle="-|>", color=ORANGE, lw=1.3),
    )
    axes[0, 0].text(
        172.5,
        0.50,
        "Same $\\Delta p$\nretains either $q$",
        ha="center",
        va="center",
        fontsize=7.4,
        color=INK,
        fontweight="bold",
    )
    axes[0, 0].set(
        xlabel=r"Derived protonmotive force $\Delta p$ (mV)",
        ylabel="Retained command",
        xlim=(125, 215),
        ylim=(-0.14, 1.62),
    )
    axes[0, 0].set_yticks((0, 1), (r"$q=0$", r"$q=1$"))
    _opaque_legend(axes[0, 0], loc="upper center", ncol=2, fontsize=6.6, handlelength=2.0)
    _quiet_axis(axes[0, 0], "a", label_x=-0.16, label_y=1.04)

    # b: Matched-state history separation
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
            lw=1.85,
            label=f"$q(0)={initial_relay}$",
        )
        axes[0, 1].scatter(
            trace["event_time"],
            1000.0 * trace["event_delta_p_v"],
            s=22,
            marker="o" if initial_relay else "s",
            facecolor="white",
            edgecolor=color,
            linewidth=1.1,
            zorder=4,
        )
    axes[0, 1].scatter(
        [0.0],
        [1000.0 * initial_delta_p],
        marker="*",
        s=70,
        color=INK,
        zorder=6,
        clip_on=False,
    )
    for threshold, color in (
        (parameters.hysteresis_on_v, ORANGE),
        (parameters.hysteresis_off_v, BLUE),
    ):
        axes[0, 1].axhline(1000.0 * threshold, color=color, lw=0.9, ls=":")
    axes[0, 1].set(
        xlabel="Normalized cell-cycle time",
        ylabel=r"Derived $\Delta p$ (mV)",
        xlim=(0, 1),
        ylim=(149, 196),
    )
    axes[0, 1].text(
        0.31,
        185.0,
        r"$q(0)=1$",
        color=BLUE,
        ha="left",
        va="bottom",
        fontsize=7.3,
        fontweight="bold",
    )
    axes[0, 1].text(
        0.09,
        161.2,
        r"$q(0)=0$",
        color=ORANGE,
        ha="left",
        va="top",
        fontsize=7.3,
        fontweight="bold",
    )
    separation_mV = 1000.0 * np.abs(
        history_traces[1]["delta_p"] - history_traces[0]["delta_p"]
    )
    separation_index = int(np.argmax(separation_mV))
    separation_time = float(history_traces[0]["time"][separation_index])
    separation_low, separation_high = sorted(
        (
            1000.0 * float(history_traces[0]["delta_p"][separation_index]),
            1000.0 * float(history_traces[1]["delta_p"][separation_index]),
        )
    )
    axes[0, 1].annotate(
        "",
        xy=(separation_time, separation_high),
        xytext=(separation_time, separation_low),
        arrowprops=dict(arrowstyle="<->", color=INK, lw=1.1),
    )
    axes[0, 1].text(
        separation_time - 0.025,
        0.5 * (separation_low + separation_high),
        f"{separation_mV[separation_index]:.1f} mV",
        ha="right",
        va="center",
        fontsize=7.4,
        color=INK,
        fontweight="bold",
    )
    axes[0, 1].text(
        0.075,
        171.0,
        r"Same $\Delta p_0$",
        ha="left",
        va="bottom",
        fontsize=6.9,
        color=INK,
    )
    _quiet_axis(axes[0, 1], "b", label_x=-0.16, label_y=1.04)

    # c-d: Held-out source-triangle predictions from Phase 2 blind broad-start fits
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

    relay_row = comp_rows["two_threshold_relay"]
    relay_wrss = float(relay_row["calibration_weighted_rss"])
    relay_nll = float(relay_row["total_heldout_gaussian_nll"])
    relay_unmatched = int(relay_row["heldout_unmatched_events"])

    for axis, variable, scale, observed, ylabel, panel in (
        (axes[1, 0], "delta_psi", 1000.0, observed_psi, r"$\Delta\Psi_m$ (mV)", "c"),
        (axes[1, 1], "delta_pH", 1.0, observed_pH, r"$\Delta\mathrm{pH}$ (pH units)", "d"),
    ):
        axis.axvspan(2.0, 5.0, color="#EEF1F4", alpha=0.8, zorder=0)
        axis.axvline(2.0, color="#C2CBD4", lw=0.8, ls=":", zorder=1)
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
            s=14,
            facecolor="white",
            edgecolor=INK,
            linewidth=0.75,
            alpha=0.92,
            zorder=5,
            label="Synthetic obs.",
        )
        axis.text(
            1.5,
            1.02,
            "Baseline",
            transform=axis.get_xaxis_transform(),
            ha="center",
            va="bottom",
            color=MUTED,
            fontsize=6.6,
        )
        axis.text(
            3.5,
            1.02,
            "Held-out source ramp",
            transform=axis.get_xaxis_transform(),
            ha="center",
            va="bottom",
            color=MUTED,
            fontsize=6.6,
            fontweight="bold",
        )
        axis.set(xlabel="Normalized time (cycles)", ylabel=ylabel, xlim=(1.0, 5.0))
        _quiet_axis(axis, panel, label_x=-0.16, label_y=1.05)

    axes[1, 0].set_ylim(102.0, 156.0)
    axes[1, 1].set_ylim(0.500, 0.646)  # keep the legend below every curve and point
    axes[1, 0].text(
        0.02,
        0.04,
        f"Relay wRSS = {relay_wrss:.2f}, NLL = {relay_nll:.2f}, {relay_unmatched} unmatched".replace("-", "−"),
        transform=axes[1, 0].transAxes,
        ha="left",
        va="bottom",
        fontsize=6.0,
        color=BLUE,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#D0D7DE", lw=0.6),
        zorder=6,
    )
    _opaque_legend(
        axes[1, 1],
        loc="lower left",
        ncol=2,
        fontsize=6.1,
        handlelength=2.4,
        columnspacing=0.8,
        borderpad=0.3,
    )

    # e: 10/10 blind noisy parameter recovery (Phase 2)
    param_order = (
        ("electrical_storage_time", r"$\tau_\Psi$"),
        ("chemical_storage_time", r"$\tau_H$"),
        ("proton_leak_conductance", r"$g_L$"),
        ("atp_load_conductance", r"$g_{\mathrm{ATP}}$"),
        ("cell_cycle_pump_gain", r"$k_c$"),
        ("hysteresis_on_v", r"$p_{\mathrm{on}}$"),
        ("hysteresis_off_v", r"$p_{\mathrm{off}}$"),
    )
    by_param: dict[str, list[float]] = {k: [] for k, _ in param_order}
    wmsr_by_rep: dict[int, float] = {}
    conv_by_rep: dict[int, bool] = {}
    for row in recovery_rows:
        pname = row["parameter"]
        if pname in by_param:
            by_param[pname].append(float(row["estimate"]) / float(row["truth"]))
        rep = int(row["replicate"])
        wmsr_by_rep[rep] = float(row["weighted_mean_squared_residual"])
        conv_by_rep[rep] = row["noise_floor_converged"].strip().lower() == "true"

    y_rec = np.arange(len(param_order))
    ratios_all = []
    for idx, (pname, _) in enumerate(param_order):
        vals = np.asarray(by_param[pname], dtype=float)
        ratios_all.extend(vals.tolist())
        med = float(np.median(vals))
        q05 = float(np.quantile(vals, 0.05))
        q95 = float(np.quantile(vals, 0.95))
        axes[2, 0].scatter(
            vals,
            np.full_like(vals, idx),
            s=12,
            color="#88B2DF",
            alpha=0.7,
            zorder=2,
        )
        axes[2, 0].errorbar(
            med,
            idx,
            xerr=[[med - q05], [q95 - med]],
            fmt="o",
            ms=4.8,
            color=BLUE,
            ecolor=BLUE,
            markerfacecolor="white",
            markeredgewidth=1.4,
            capsize=2.6,
            elinewidth=1.4,
            zorder=4,
        )
    axes[2, 0].axvline(1.0, color=INK, ls="--", lw=0.95, zorder=1)
    axes[2, 0].set_yticks(y_rec, [lbl for _, lbl in param_order])
    axes[2, 0].invert_yaxis()
    axes[2, 0].set_xlabel("Blind estimate / generating truth")
    axes[2, 0].set_xlim(min(0.65, min(ratios_all) - 0.06), max(1.88, max(ratios_all) + 0.08))
    wmsr_vals = list(wmsr_by_rep.values())
    n_conv = sum(conv_by_rep.values())
    axes[2, 0].text(
        0.97,
        0.06,
        f"{n_conv}/{len(conv_by_rep)} noise-floor converged\n"
        f"wMSR = {min(wmsr_vals):.3f}–{max(wmsr_vals):.3f}",
        transform=axes[2, 0].transAxes,
        ha="right",
        va="bottom",
        fontsize=6.4,
        color=GREEN,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", facecolor=GREEN_LIGHT, edgecolor=GREEN, lw=0.7),
        zorder=5,
    )
    _quiet_axis(axes[2, 0], "e", label_x=-0.16, label_y=1.04)

    # f: Symmetric 3x3 blind cross-recovery confusion matrix (held-out Delta NLL)
    fam_order = (
        "two_threshold_relay",
        "single_threshold_relaxation",
        "memoryless_sigmoid",
    )
    fam_short = ("Relay", "Single +\nrelax.", "Sigmoid")
    lookup = {
        (row["truth_controller_kind"], row["fitted_controller_kind"]): row
        for row in cross_rows
    }
    dnll_mat = np.zeros((3, 3), dtype=float)
    for i, truth_k in enumerate(fam_order):
        for j, fit_k in enumerate(fam_order):
            dnll_mat[i, j] = float(lookup[(truth_k, fit_k)]["delta_heldout_gaussian_nll"])
    # Log-scaled color shading so both +24 and +1678 are visually distinct while diagonal=0 stands out
    color_mat = np.log1p(dnll_mat)
    axes[2, 1].imshow(color_mat, cmap="Blues", aspect="auto", vmin=0.0, vmax=float(color_mat.max()) * 1.15)
    for i, truth_k in enumerate(fam_order):
        for j, fit_k in enumerate(fam_order):
            row = lookup[(truth_k, fit_k)]
            dnll = float(row["delta_heldout_gaussian_nll"])
            rank = int(row["heldout_rank"])
            is_win = row["is_winner"].strip().lower() == "true"
            if is_win:
                cell_txt = f"Rank {rank}\nΔNLL = 0"
                txt_color = GREEN
                weight = "bold"
                axes[2, 1].add_patch(
                    plt.Rectangle(
                        (j - 0.48, i - 0.48),
                        0.96,
                        0.96,
                        fill=True,
                        facecolor=GREEN_LIGHT,
                        edgecolor=GREEN,
                        linewidth=1.5,
                        zorder=2,
                    )
                )
            else:
                cell_txt = f"Rank {rank}\n+{dnll:.1f}"
                txt_color = "white" if color_mat[i, j] > 0.55 * float(color_mat.max()) else INK
                weight = "normal"
            axes[2, 1].text(
                j,
                i,
                cell_txt,
                ha="center",
                va="center",
                fontsize=6.6,
                fontweight=weight,
                color=txt_color,
                zorder=3,
            )
    axes[2, 1].set_xticks(range(3), fam_short)
    axes[2, 1].set_yticks(range(3), fam_short)
    axes[2, 1].set_xlabel("Fitted controller family (blind)")
    axes[2, 1].set_ylabel("Generating truth")
    axes[2, 1].set_title(
        "3×3 blind cross-recovery (held-out ΔNLL)",
        fontsize=7.3,
        color=MUTED,
        pad=4,
    )
    for spine in axes[2, 1].spines.values():
        spine.set_visible(True)
        spine.set_color("#C2CBD4")
        spine.set_linewidth(0.7)
    _panel_label(axes[2, 1], "f", x=-0.18, y=1.06)

    if write_source_data:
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
    """Render Figure 2 once and publish byte-identical canonical PNG and 300-DPI TIFF copies."""

    fig2_render = figure2_proposal()
    fig2_targets = (
        ROOT / "figures" / "reference" / "Fig2_reference.png",
        ROOT / "figures" / "reference" / "Fig2_reference_minimal.png",
        ROOT / "figures" / "fig02_control_architecture_revised.png",
        ROOT / "manuscript" / "figures" / "fig02_control_architecture_revised.png",
        PLOS_OUT / "Fig2.png",
        SREP_OUT / "Fig2.png",
    )
    _export_rgb(
        fig2_render,
        png_targets=fig2_targets,
        tiff_targets=(PLOS_OUT / "Fig2.tif", SREP_OUT / "Fig2.tiff"),
        normalize_source=True,
    )
    return fig2_targets[1]


def main(*, write_source_data: bool = True) -> dict[str, str]:
    """Regenerate the active fast-model figures (Figs. 2-5) and canonical copies."""

    outputs = {
        "Fig2": publish_figure2(),
        "Fig3": figure3_primary(write_source_data=write_source_data),
        "Fig4": figure4_primary(write_source_data=write_source_data),
        "Fig5": figure5_hysteresis_sufficiency(write_source_data=write_source_data),
    }
    return {key: str(value) for key, value in outputs.items()}


if __name__ == "__main__":
    main()
