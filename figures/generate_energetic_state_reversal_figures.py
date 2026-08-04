"""Render prospective mitochondrial energetic-state reversal figures."""

from __future__ import annotations

import csv
import json
import shutil
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.energetic_state_reversal import EnergeticStateReversalParameters  # noqa: E402


ARTIFACTS = ROOT / "artifacts"
OUTPUT = ROOT / "figures" / "energetic_state_reversal"
OUTPUT.mkdir(parents=True, exist_ok=True)
PLOS_OUTPUT = ROOT / "manuscript" / "plos_figures"

INK = "#16212D"
MUTED = "#596675"
GREEN = "#176B3A"
GREEN_PALE = "#EAF4EC"
BLUE = "#1558A2"
BLUE_PALE = "#EDF4FD"
ORANGE = "#D85A08"
ORANGE_PALE = "#FFF2E8"
RED = "#B62B20"
GREY = "#5A6570"
GREY_PALE = "#F3F5F6"


def _save(fig: plt.Figure, name: str) -> Path:
    path = OUTPUT / name
    fig.savefig(path, dpi=220, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Wrote: {path}")
    return path


def _panel_label(axis: plt.Axes, label: str) -> None:
    axis.text(
        -0.055,
        1.02,
        label,
        transform=axis.transAxes,
        fontsize=13,
        fontweight="bold",
        ha="left",
        va="bottom",
        color=INK,
        clip_on=False,
    )


def _load_csv(name: str) -> list[dict[str, str]]:
    with (ARTIFACTS / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"No rows supplied for {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _publish_main_figure6(source: Path) -> tuple[Path, Path]:
    """Publish the exploratory slow-state panel as main-text Figure 6."""

    PLOS_OUTPUT.mkdir(parents=True, exist_ok=True)
    for stale_name in ("S1_Fig.png", "S1_Fig.tif"):
        stale = PLOS_OUTPUT / stale_name
        if stale.exists():
            stale.unlink()
    png_target = PLOS_OUTPUT / "Fig6.png"
    tif_target = PLOS_OUTPUT / "Fig6.tif"
    shutil.copy2(source, png_target)
    with Image.open(source) as image:
        prepared = image.convert("RGB")
        prepared.thumbnail((2250, 2625), Image.Resampling.LANCZOS)
        prepared.save(
            tif_target,
            format="TIFF",
            dpi=(300, 300),
            compression="tiff_lzw",
        )
    return png_target, tif_target


def _box(
    axis: plt.Axes,
    x: float,
    y: float,
    width: float,
    height: float,
    *,
    face: str,
    edge: str,
    title: str,
    body: str,
    title_size: float = 13,
    body_size: float = 11,
) -> None:
    patch = FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle="round,pad=0.012,rounding_size=0.025",
        linewidth=2.0,
        edgecolor=edge,
        facecolor=face,
    )
    axis.add_patch(patch)
    axis.text(
        x + width / 2,
        y + height * 0.77,
        title,
        ha="center",
        va="center",
        color=edge,
        fontsize=title_size,
        fontweight="bold",
    )
    axis.text(
        x + width / 2,
        y + height * 0.40,
        body,
        ha="center",
        va="center",
        color=INK,
        fontsize=body_size,
        linespacing=1.45,
    )


def _arrow(
    axis: plt.Axes,
    start: tuple[float, float],
    end: tuple[float, float],
    *,
    color: str,
    label: str | None = None,
    label_offset: tuple[float, float] = (0.0, 0.0),
) -> None:
    axis.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            mutation_scale=18,
            linewidth=2.2,
            color=color,
            connectionstyle="arc3,rad=0.0",
        )
    )
    if label:
        axis.text(
            0.5 * (start[0] + end[0]) + label_offset[0],
            0.5 * (start[1] + end[1]) + label_offset[1],
            label,
            color=color,
            fontsize=10.5,
            ha="center",
            va="center",
        )


def figure7_architecture() -> Path:
    fig, axis = plt.subplots(figsize=(16, 8.5))
    axis.set_xlim(0, 1)
    axis.set_ylim(0, 1)
    axis.axis("off")
    axis.text(
        0.5,
        0.94,
        "Prospective post-withdrawal bioenergetic persistence",
        ha="center",
        fontsize=12.5,
        color=MUTED,
    )

    _box(
        axis,
        0.025,
        0.46,
        0.215,
        0.32,
        face=GREEN_PALE,
        edge=GREEN,
        title="IMPOSED MODEL INPUTS",
        body=(
            "$c(t)$: phase program\n"
            "$u_{res}(t)$: restriction-promoting input\n"
            "$u_{rec}(t)$: recovery-promoting input\n"
            "all protocol amplitudes normalized"
        ),
        title_size=12,
        body_size=10.2,
    )
    _box(
        axis,
        0.275,
        0.43,
        0.22,
        0.38,
        face=ORANGE_PALE,
        edge=ORANGE,
        title="LATENT SLOW STATE",
        body=(
            "$z\\in[0,1]$: phase responsive $\\leftrightarrow$ phase restricted\n"
            "$\\tau_z\\dot z=4z(1-z)(z-\\frac{1}{2})$\n"
            "$+u_{res}(1-z)-u_{rec}z$\n"
            "two zero-input stable basins; $z=1/2$ boundary"
        ),
        title_size=12,
        body_size=10.4,
    )
    _box(
        axis,
        0.53,
        0.39,
        0.255,
        0.46,
        face=ORANGE_PALE,
        edge=ORANGE,
        title="HYPOTHETICAL COUPLING",
        body=(
            "$\\mu=1-z$: cycle-modulation factor\n"
            "$D_{eff}=\\bar D+\\mu(D_c-\\bar D)$\n"
            "$s_{eff}=\\bar s+\\mu(s_c-\\bar s)$\n"
            "$q_{eff}=\\mu q+zq_*$\n"
            "$q_*$: derived mean-load balance"
        ),
        title_size=12,
        body_size=10.2,
    )
    _box(
        axis,
        0.82,
        0.43,
        0.155,
        0.38,
        face=BLUE_PALE,
        edge=BLUE,
        title="SIMULATED PLANT\nAND READOUTS",
        body=(
            "calibratable:\n$\\Delta\\Psi_m$, $\\Delta pH$\n\n"
            "derived:\n$\\Delta p$, within-cycle span,\n"
            "trajectory length,\nrelay events"
        ),
        title_size=11.2,
        body_size=9.4,
    )
    _arrow(
        axis,
        (0.24, 0.62),
        (0.275, 0.62),
        color=GREEN,
        label="$u_{res},u_{rec}$",
        label_offset=(0.0, 0.035),
    )
    axis.plot(
        [0.24, 0.255, 0.255, 0.515],
        [0.50, 0.50, 0.34, 0.34],
        color=GREEN,
        lw=2.2,
        solid_capstyle="round",
    )
    _arrow(axis, (0.515, 0.34), (0.53, 0.48), color=GREEN)
    axis.text(
        0.39,
        0.315,
        "$c(t)$ bypasses the slow state",
        color=GREEN,
        fontsize=9.5,
        ha="center",
    )
    _arrow(axis, (0.495, 0.62), (0.53, 0.62), color=ORANGE)
    _arrow(axis, (0.785, 0.62), (0.82, 0.62), color=ORANGE)

    axis.text(
        0.5,
        0.135,
        (
            "Testable output: persistent recovery of within-cycle ΔΨₘ–ΔpH dynamics after input withdrawal."
        ),
        ha="center",
        va="center",
        fontsize=11.3,
        color=BLUE,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.5", facecolor=BLUE_PALE, edgecolor=BLUE),
    )
    axis.text(
        0.5,
        0.065,
        "Observation contract: z, μ, and qeff are model-defined latent quantities requiring independent calibration.",
        ha="center",
        va="center",
        fontsize=10.4,
        color=RED,
        fontweight="bold",
    )
    return _save(fig, "Future_Fig7_state_reversal_architecture.png")


def figure6_slow_state_protocol() -> Path:
    rows = _load_csv("energetic_state_reversal_protocol.csv")
    time = np.array([float(row["time_cycles"]) for row in rows])
    u_restrict = np.array([float(row["restriction_input"]) for row in rows])
    u_recover = np.array([float(row["recovery_input"]) for row in rows])
    slow_state = np.array([float(row["slow_state_z"]) for row in rows])
    delta_psi = np.array([float(row["delta_psi_mV"]) for row in rows])
    delta_pH = np.array([float(row["delta_pH"]) for row in rows])
    delta_p = np.array([float(row["delta_p_mV"]) for row in rows])

    cycle_index = np.arange(int(np.floor(time.max())))
    span_psi = np.empty_like(cycle_index, dtype=float)
    span_pH = np.empty_like(cycle_index, dtype=float)
    span_pmf = np.empty_like(cycle_index, dtype=float)
    for index, cycle in enumerate(cycle_index):
        mask = (time >= cycle) & (time < cycle + 1)
        span_psi[index] = np.ptp(delta_psi[mask])
        span_pH[index] = np.ptp(delta_pH[mask])
        span_pmf[index] = np.ptp(delta_p[mask])
    baseline_slice = slice(1, 4)
    relative_psi = 100 * span_psi / np.mean(span_psi[baseline_slice])
    relative_pH = 100 * span_pH / np.mean(span_pH[baseline_slice])
    relative_pmf = 100 * span_pmf / np.mean(span_pmf[baseline_slice])
    cycle_centres = cycle_index + 0.5

    fig, axes = plt.subplots(2, 2, figsize=(14, 9.2), constrained_layout=True)

    axes[0, 0].fill_between(
        time,
        0,
        u_restrict,
        color=GREEN,
        alpha=0.75,
        label="$u_{res}$: restriction input",
    )
    axes[0, 0].fill_between(
        time,
        0,
        u_recover,
        color=ORANGE,
        alpha=0.75,
        label="$u_{rec}$: recovery input",
    )
    axes[0, 0].set(
        ylabel="normalized input",
        xlim=(0, 30),
    )
    input_legend = axes[0, 0].legend(
        frameon=True,
        facecolor="white",
        edgecolor="#B8C0C8",
        framealpha=1.0,
        fontsize=9.1,
        loc="upper center",
        bbox_to_anchor=(0.47, 0.84),
        borderpad=0.45,
        labelspacing=0.35,
    )
    input_legend.get_frame().set_linewidth(0.8)

    axes[0, 1].plot(time, slow_state, color=ORANGE, lw=2.5)
    axes[0, 1].axhline(
        0.5,
        color=GREY,
        lw=1.2,
        ls="--",
        label="$z=0.5$: zero-input basin boundary",
    )
    axes[0, 1].set(
        ylabel="latent slow state $z$",
        ylim=(-0.03, 1.04),
        xlim=(0, 30),
    )
    axes[0, 1].text(
        29.5,
        0.5,
        "$z=0.5$",
        ha="right",
        va="bottom",
        color=GREY,
        fontsize=9,
    )

    axes[1, 0].plot(time, delta_p, color=INK, lw=2.2)
    axes[1, 0].axhline(
        155,
        color=ORANGE,
        lw=1.2,
        ls="--",
        label="$p_{on}$",
    )
    axes[1, 0].axhline(
        190,
        color=RED,
        lw=1.2,
        ls="--",
        label="$p_{off}$",
    )
    axes[1, 0].set(
        ylabel="derived $\\Delta p$ (mV)",
        xlabel="model cycles",
        xlim=(0, 30),
    )
    axes[1, 0].text(
        29.5,
        155,
        "$p_{on}$",
        ha="right",
        va="bottom",
        color=ORANGE,
        fontsize=9,
    )
    axes[1, 0].text(
        29.5,
        190,
        "$p_{off}$",
        ha="right",
        va="bottom",
        color=RED,
        fontsize=9,
    )

    axes[1, 1].plot(
        cycle_centres,
        relative_psi,
        color=BLUE,
        marker="o",
        ms=3,
        lw=2.0,
        label="$\\Delta\\Psi_m$ span",
    )
    axes[1, 1].plot(
        cycle_centres,
        relative_pH,
        color=GREEN,
        marker="s",
        ms=3,
        lw=2.0,
        ls="--",
        label="$\\Delta pH$ span",
    )
    axes[1, 1].plot(
        cycle_centres,
        relative_pmf,
        color=INK,
        marker="^",
        ms=3,
        lw=2.0,
        ls=":",
        label="$\\Delta p$ span",
    )
    axes[1, 1].axhline(100, color=GREY, lw=1.0, ls="--")
    axes[1, 1].set(
        ylabel="within-cycle span (% of baseline)",
        xlabel="model cycles",
        xlim=(0, 30),
        ylim=(-5, 125),
    )
    axes[1, 1].legend(
        frameon=True,
        facecolor="white",
        edgecolor="#B8C0C8",
        framealpha=1.0,
        fontsize=8.5,
        loc="upper right",
    )

    for panel_index, axis in enumerate(axes.flat):
        axis.grid(alpha=0.18)
        axis.axvspan(4, 7, color=GREEN, alpha=0.06)
        axis.axvspan(15, 15.6, color=ORANGE, alpha=0.07)
        axis.axvspan(20, 23, color=ORANGE, alpha=0.10)
        _panel_label(axis, chr(ord("A") + panel_index))
    axes[0, 0].text(
        5.5,
        0.91,
        "restriction",
        color=GREEN,
        ha="center",
        fontsize=9.5,
        fontweight="bold",
    )
    axes[0, 0].text(
        15.3,
        0.58,
        "short pulse",
        color=ORANGE,
        ha="center",
        fontsize=8.5,
    )
    axes[0, 0].text(
        21.5,
        0.90,
        "long\npulse",
        color="white",
        ha="center",
        fontsize=9.5,
        fontweight="bold",
    )
    span_rows = [
        {
            "cycle": int(cycle),
            "cycle_centre": float(centre),
            "delta_psi_span_mV": float(psi_span),
            "delta_pH_span": float(ph_span),
            "delta_p_span_mV": float(pmf_span),
            "delta_psi_span_percent_baseline": float(relative_psi_value),
            "delta_pH_span_percent_baseline": float(relative_ph_value),
            "delta_p_span_percent_baseline": float(relative_pmf_value),
        }
        for (
            cycle,
            centre,
            psi_span,
            ph_span,
            pmf_span,
            relative_psi_value,
            relative_ph_value,
            relative_pmf_value,
        ) in zip(
            cycle_index,
            cycle_centres,
            span_psi,
            span_pH,
            span_pmf,
            relative_psi,
            relative_pH,
            relative_pmf,
            strict=True,
        )
    ]
    _write_rows(ARTIFACTS / "Fig6_cycle_span_source_data.csv", span_rows)
    shutil.copy2(
        ARTIFACTS / "energetic_state_reversal_protocol.csv",
        ARTIFACTS / "Fig6_slow_state_source_data.csv",
    )
    for stale_name in (
        "S1_Fig_cycle_span_source_data.csv",
        "S1_Fig_source_data.csv",
    ):
        stale = ARTIFACTS / stale_name
        if stale.exists():
            stale.unlink()
    stale_source = OUTPUT / "S1_Fig_slow_state_reversal.png"
    if stale_source.exists():
        stale_source.unlink()
    return _save(fig, "Fig6_slow_state_reversal.png")


def figure9_predictions() -> Path:
    hysteresis = _load_csv("energetic_state_reversal_hysteresis.csv")
    dose = _load_csv("energetic_state_reversal_dose_duration.csv")
    report = json.loads(
        (ARTIFACTS / "energetic_state_reversal_validation.json").read_text(
            encoding="utf-8"
        )
    )
    fig, axes = plt.subplots(1, 3, figsize=(17, 5.7), constrained_layout=True)
    for sweep, color, label in (
        ("toward_restriction", GREEN, "increasing restriction-promoting input"),
        ("toward_recovery", ORANGE, "increasing recovery-promoting input"),
    ):
        selected = [row for row in hysteresis if row["sweep"] == sweep]
        axes[0].plot(
            [float(row["net_state_bias"]) for row in selected],
            [float(row["slow_state_z"]) for row in selected],
            color=color,
            lw=2.5,
            marker="o",
            ms=2.2,
            label=label,
        )
    axes[0].axhline(0.5, color=GREY, ls="--", lw=1)
    axes[0].axvline(0, color=GREY, ls=":", lw=1)
    axes[0].set(
        xlabel="net normalized bias  ($u_{res}-u_{rec}$)",
        ylabel="latent slow state $z$",
        title="A  The latent state depends on input history",
    )
    axes[0].legend(frameon=False, fontsize=9)
    axes[0].grid(alpha=0.18)

    amplitudes = np.array(sorted({float(row["pulse_amplitude"]) for row in dose}))
    durations = np.array(
        sorted({float(row["pulse_duration_cycles"]) for row in dose})
    )
    final_lock = np.empty((len(durations), len(amplitudes)))
    lookup = {
        (float(row["pulse_duration_cycles"]), float(row["pulse_amplitude"])): float(
            row["final_slow_state_after_input_free_recovery"]
        )
        for row in dose
    }
    for i, duration in enumerate(durations):
        for j, amplitude in enumerate(amplitudes):
            final_lock[i, j] = lookup[(duration, amplitude)]
    image = axes[1].imshow(
        final_lock,
        origin="lower",
        aspect="auto",
        extent=(
            amplitudes.min(),
            amplitudes.max(),
            durations.min(),
            durations.max(),
        ),
        cmap="viridis",
        vmin=0,
        vmax=1,
    )
    axes[1].contour(
        amplitudes,
        durations,
        final_lock,
        levels=[0.5],
        colors=[INK],
        linewidths=1.6,
    )
    axes[1].scatter([0.5], [0.6], color=RED, marker="x", s=65, label="subthreshold")
    axes[1].scatter([1.0], [3.0], color=BLUE, marker="*", s=90, label="reversal")
    axes[1].set(
        xlabel="normalized reversal-bias amplitude",
        ylabel="pulse duration (model cycles)",
        title="B  Persistent state after eight input-free cycles",
    )
    axes[1].text(
        0.33,
        3.55,
        "high-persistence state",
        color="white",
        fontsize=10,
        fontweight="bold",
        ha="center",
    )
    axes[1].text(
        1.03,
        3.55,
        "input-free\nrecovery",
        color="white",
        fontsize=9.5,
        fontweight="bold",
        ha="center",
    )
    axes[1].legend(frameon=False, fontsize=9, loc="upper left")
    fig.colorbar(image, ax=axes[1], label="final slow state $z$")

    metrics = report["window_metrics"]
    metric_keys = (
        "phase_responsive_baseline",
        "phase_restricted_post_input",
        "phase_responsive_after_long_recovery",
    )
    labels = (
        "phase\nresponsive",
        "phase\nrestricted",
        "recovered\nphase responsive",
    )
    pmf_span = np.array(
        [metrics[key]["delta_p_span_mV"] for key in metric_keys], dtype=float
    )
    path_length = np.array(
        [metrics[key]["state_space_path_per_cycle"] for key in metric_keys],
        dtype=float,
    )
    switches = np.array(
        [metrics[key]["relay_switches_per_cycle"] for key in metric_keys],
        dtype=float,
    )
    relative_pmf = 100 * pmf_span / pmf_span[0]
    relative_path = 100 * path_length / path_length[0]
    positions = np.arange(3)
    width = 0.34
    bars_pmf = axes[2].bar(
        positions - width / 2,
        relative_pmf,
        width,
        color=BLUE,
        label="$\\Delta p$ span",
    )
    bars_path = axes[2].bar(
        positions + width / 2,
        relative_path,
        width,
        color=GREEN,
        hatch="//",
        label="state-space path length",
    )
    for bar, raw in zip(bars_pmf, pmf_span, strict=True):
        axes[2].text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + 3,
            f"{raw:.1f} mV",
            ha="center",
            va="bottom",
            fontsize=8.2,
            color=BLUE,
        )
    for bar, raw in zip(bars_path, path_length, strict=True):
        axes[2].text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + 3,
            f"{raw:.2f}/cycle",
            ha="center",
            va="bottom",
            fontsize=8.2,
            color=GREEN,
        )
    for index, value in enumerate(switches):
        axes[2].text(
            positions[index],
            114,
            f"relay events: {value:.0f}",
            ha="center",
            va="bottom",
            fontsize=8.5,
            color=INK,
            fontweight="bold",
        )
    axes[2].set(
        xticks=positions,
        xticklabels=labels,
        ylabel="dynamic range (% of baseline)",
        ylim=(0, 125),
        title="C  Bioenergetic dynamics after input withdrawal",
    )
    axes[2].legend(frameon=False, fontsize=8.5, loc="upper center", ncol=2)
    axes[2].grid(axis="y", alpha=0.18)

    fig.text(
        0.5,
        -0.025,
        (
            "All amplitudes are normalized model coordinates. Reversal denotes "
            "recovery of phase-resolved energetic dynamics."
        ),
        ha="center",
        color=MUTED,
        fontsize=10.5,
    )
    return _save(fig, "Future_Fig9_state_reversal_predictions.png")


def main() -> dict[str, str]:
    parameters = EnergeticStateReversalParameters()
    parameters.validate()
    required = (
        "energetic_state_reversal_protocol.csv",
    )
    missing = [name for name in required if not (ARTIFACTS / name).exists()]
    if missing:
        raise FileNotFoundError(
            "Run analysis/run_energetic_state_reversal.py first; missing "
            + ", ".join(missing)
        )
    source = figure6_slow_state_protocol()
    png_target, tif_target = _publish_main_figure6(source)
    outputs = {
        "Fig6_source": source,
        "Fig6_png": png_target,
        "Fig6_tif": tif_target,
    }
    return {name: str(path) for name, path in outputs.items()}


if __name__ == "__main__":
    main()
