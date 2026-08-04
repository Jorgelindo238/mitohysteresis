import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "artifacts" / "electrochemical_boundedness_screen.json"


def test_boundedness_screen_uses_current_basal_source_and_scoped_claim():
    report = json.loads(REPORT.read_text(encoding="utf-8"))
    assert report["fixed_basal_source_fraction"] == 0.05
    assert report["model_parameters"]["basal_pump_fraction"] == 0.05
    assert report["screen"]["draws"] == 128
    assert report["screen"]["accepted"] == 128
    assert "finite-horizon" in report["claim_boundary"]
    assert "not a recurrent-orbit" in report["claim_boundary"]
