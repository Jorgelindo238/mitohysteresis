import csv
import json
from collections import defaultdict
from pathlib import Path

from PIL import Image
import pytest

from manuscript.build_submission_package import (
    FIGURE_COUNT,
    FULL_TITLE,
    SUPPORTING_FIGURES,
)

ROOT = Path(__file__).resolve().parents[1]
ARTIFACTS = ROOT / "artifacts"
PLOS = ROOT / "manuscript" / "plos_figures"


def _rows(name: str):
    with (ARTIFACTS / name).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def test_primary_figure_source_data_match_retained_panel_contract():
    assert len(_rows("Fig3_source_data.csv")) >= 1000
    assert len(_rows("Fig3_event_source_data.csv")) == 2
    assert len(_rows("Fig4_source_data.csv")) == 4
    fig5a = _rows("Fig5A_source_data.csv")
    assert len(fig5a) == 1000
    assert {row["sweep_direction"] for row in fig5a} == {"increasing", "decreasing"}
    fig5b = _rows("Fig5B_source_data.csv")
    assert len(fig5b) == 4002
    assert {int(row["initial_relay"]) for row in fig5b} == {0, 1}
    assert len(_rows("Fig5C_source_data.csv")) == 32
    assert len(_rows("Fig5D_source_data.csv")) == 32


def test_figure5_isolates_relay_history_and_heldout_measurement_predictions():
    matched = _rows("Fig5B_source_data.csv")
    by_relay: dict[int, list[dict[str, str]]] = defaultdict(list)
    for row in matched:
        by_relay[int(row["initial_relay"])].append(row)
    for rows in by_relay.values():
        rows.sort(key=lambda row: float(row["time_cycles"]))
    for field in ("delta_psi_mV", "delta_pH", "delta_p_mV"):
        assert float(by_relay[0][0][field]) == pytest.approx(
            float(by_relay[1][0][field])
        )
    separation = max(
        abs(float(left["delta_p_mV"]) - float(right["delta_p_mV"]))
        for left, right in zip(by_relay[0], by_relay[1], strict=True)
    )
    assert separation == pytest.approx(34.03, abs=0.01)

    for name, observation in (
        ("Fig5C_source_data.csv", "observed_delta_psi_mV"),
        ("Fig5D_source_data.csv", "observed_delta_pH"),
    ):
        rows = _rows(name)
        assert all(row["protocol"] == "heldout_source_triangle" for row in rows)
        assert all(observation in row for row in rows)
        assert all("two_threshold_relay" in " ".join(row) for row in rows)


def test_primary_plos_images_are_present_and_within_upload_dimensions():
    # The code-and-data archive carries the author-supplied Fig 1 reference but
    # deliberately omits redundant prepared upload assets. In the live
    # submission workspace, all six prepared files must be present.
    first = 1
    if not (PLOS / "Fig1.png").exists():
        assert (ROOT / "figures" / "reference" / "Fig1_reference.png").is_file()
        first = 2
    for number in range(first, 7):
        png = PLOS / f"Fig{number}.png"
        tif = PLOS / f"Fig{number}.tif"
        assert png.is_file() and tif.is_file()
        with Image.open(png) as image:
            assert image.width >= 789
            assert image.height >= 600
        with Image.open(tif) as image:
            assert image.width <= 2250
            assert image.height <= 2625
            assert all(abs(float(value) - 300.0) < 0.1 for value in image.info["dpi"])


def test_figure4_phase_summaries_are_exact_aggregates_of_figure3_source_data():
    trace = _rows("Fig3_source_data.csv")
    # The end point is the start of the next cycle and is not part of the
    # within-cycle phase summaries.
    trace = [row for row in trace if float(row["cycle_coordinate"]) < 1.0 - 1e-12]
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in trace:
        grouped[row["phase"]].append(row)

    for summary in _rows("Fig4_source_data.csv"):
        rows = grouped[summary["phase"]]
        assert rows
        for trace_field, prefix in (
            ("delta_psi_mV", "delta_psi_mV"),
            ("delta_pH", "delta_pH"),
            ("delta_p_mV", "delta_p_mV"),
        ):
            values = [float(row[trace_field]) for row in rows]
            assert float(summary[f"mean_{prefix}"]) == pytest.approx(
                sum(values) / len(values), rel=0, abs=1e-12
            )
            assert float(summary[f"min_{prefix}"]) == pytest.approx(min(values))
            assert float(summary[f"max_{prefix}"]) == pytest.approx(max(values))
        relay_values = [float(row["relay_command"]) for row in rows]
        pump_values = [float(row["pump_flux_equivalent"]) for row in rows]
        assert float(summary["relay_on_fraction_percent"]) == pytest.approx(
            100.0 * sum(relay_values) / len(relay_values), rel=0, abs=1e-12
        )
        assert float(summary["mean_pump_flux_equivalent"]) == pytest.approx(
            sum(pump_values) / len(pump_values), rel=0, abs=1e-12
        )


def test_slow_extension_is_reintegrated_as_main_figure6():
    for suffix in ("png", "tif"):
        assert (PLOS / f"Fig6.{suffix}").is_file()
        assert not (PLOS / f"S1_Fig.{suffix}").exists()
    assert len(_rows("Fig6_slow_state_source_data.csv")) > 1000
    assert len(_rows("Fig6_cycle_span_source_data.csv")) >= 20
    with Image.open(PLOS / "Fig6.tif") as image:
        assert image.width <= 2250
        assert image.height <= 2625
        assert all(abs(float(value) - 300.0) < 0.1 for value in image.info["dpi"])


def test_submission_builder_uses_six_main_figures_and_no_standalone_si_figure():
    assert FIGURE_COUNT == 6
    assert SUPPORTING_FIGURES == ()
    assert FULL_TITLE.startswith("Mitochondrial energetic hysteresis as a candidate")


def test_scientific_reports_figures_meet_publication_technical_spec():
    srep = ROOT / "figures" / "scientific_reports"
    for number in range(1, 7):
        png = srep / f"Fig{number}.png"
        tiff = srep / f"Fig{number}.tiff"
        assert png.is_file() and tiff.is_file()
        with Image.open(png) as image:
            assert image.mode == "RGB"
            assert image.width >= 789
            assert image.height >= 600
        with Image.open(tiff) as image:
            assert image.mode == "RGB"
            assert getattr(image, "n_frames", 1) == 1
            assert image.info.get("compression") == "tiff_lzw"
            dpi = image.info["dpi"]
            assert all(abs(float(value) - 300.0) < 0.1 for value in dpi)
            width_mm = image.width / float(dpi[0]) * 25.4
            assert width_mm <= 180.0
            assert image.height <= 2625


def test_figure1_vector_generator_fixes_typo_and_replaces_external_raster():
    script_text = (
        ROOT / "figures" / "prepare_minimal_reference_figures.py"
    ).read_text(encoding="utf-8")
    assert "fusion-biased" in script_text
    assert "fission-biased" in script_text
    assert "fusiom-based" not in script_text
