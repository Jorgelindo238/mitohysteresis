"""Replay the separate slow-relaxation control accompanying Supplementary Fig. S1."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

if __package__:
    from .experiment import PARAM, X0, Z, exact_free
else:
    from experiment import PARAM, X0, Z, exact_free


PROTOCOLS = Path(__file__).resolve().parents[1] / "history/paired_protocols.json"
TIMES = (0., .05, .20, 1., 5., 10., 20., 40.)


def replay(step=.05):
    a, b, phase = json.loads(PROTOCOLS.read_text(encoding="utf8"))["lag_counterexample"]
    assert phase == .80 and a[-2:] == b[-2:]
    assert a[-1][1:] == [.12, .12, .82, .82, 1.]
    assert np.array_equal(np.array(a)[:, [0, 1, 2, 5]], np.array(b)[:, [0, 1, 2, 5]])

    def exposure(seq):
        return sum(dt * (d0 + d1) / 2 for dt, _, _, d0, d1, _ in seq)

    assert abs(exposure(a) - exposure(b)) < 1e-12

    def arm(seq):
        assert abs(sum(row[0] for row in seq[:-1]) - phase) < 1e-12
        state = X0.copy()
        for row in seq[:-1]:
            state, _ = exact_free(state, PARAM["lag"], row)
        states = [state]
        # Continue the final constant inputs past phase 1 without cycling or resetting q.
        for dt in np.diff(TIMES):
            state, _ = exact_free(state, PARAM["lag"], [dt, *seq[-1][1:]], step=step)
            states.append(state)
        return np.array(states)

    x, y = arm(a), arm(b)
    return [dict(cycles_since_match=t, psi_gap_mV=psi, pH_gap=chem/Z,
                 pmf_gap_mV=psi+chem, command_gap=q)
            for t, (psi, chem, q) in zip(TIMES, x-y, strict=True)]


if __name__ == "__main__":
    rows = replay()
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
