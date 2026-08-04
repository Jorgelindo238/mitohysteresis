from __future__ import annotations

import pytest

from analysis.remove_deprecated_horsepower_aliases import clean_json_value
from src.model_circuit import MitochondrialCircuitModel


def test_model_exports_only_the_physical_h_name() -> None:
    model = MitochondrialCircuitModel()
    control = model.compute_control_layer(0.0, model.get_initial_conditions())

    assert "h" in control
    assert "pmf_to_voltage_ratio" in control
    assert "horsepower_ratio" not in control
    assert not hasattr(model, "compute_horsepower")
    assert not hasattr(model, "compute_horsepower_ratio")


def test_artifact_migration_removes_only_equal_numeric_aliases() -> None:
    payload = {
        "row": {
            "h": 1.25,
            "horsepower_ratio": 1.25,
            "h_mean": 1.20,
            "horsepower_ratio_mean": 1.20,
        }
    }

    assert clean_json_value(payload) == {"row": {"h": 1.25, "h_mean": 1.20}}


def test_artifact_migration_rejects_unequal_aliases() -> None:
    with pytest.raises(ValueError, match="unequal aliases"):
        clean_json_value({"h": 1.0, "horsepower_ratio": 2.0})
