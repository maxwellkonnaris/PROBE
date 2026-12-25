from pathlib import Path

import pytest

from probe_sequencing import sensitivity, tables
from validation.scoring import damage, noise


def test_manual_checks_math_only():
    # Five pairs of two profiles, with finite-sample variance 10/9.
    x = [[4, 6], [6, 4]] * 5
    for outcome in ("counts", "composition"):
        row = noise(x, [[3, 2], [2, 3]], outcome)
        assert row["ratio"] == pytest.approx(0.9)
        assert row["status"] == "pass"
        assert noise(x, [[5, 0], [0, 5]], outcome)["status"] == "warn"
        assert (
            noise([[1, 1]] * 10, [[1, 0], [0, 1]], outcome)["status"] == "unavailable"
        )
    assert damage([10, 8, 3], 0.6, 0.4)
    assert not damage([10, 10, 3], 0.6, 0.4)
    assert not damage([10, 8, 3], 0.3, 0.7)
    path = Path(__file__).parents[1] / "validation/check.py"
    compile(path.read_text(encoding="utf8"), str(path), "exec")


def test_calibration_warning_from_table(tmp_path):
    src = tmp_path / "in"
    src.mkdir()
    tables.write_rows(
        src / "design.tsv",
        [
            dict(
                dataset="D",
                workflow="W",
                run=str(i),
                role="choice",
                reason="fixture",
                configuration='{"cut":["W",%s]}' % i,
            )
            for i in range(2)
        ],
    )
    tables.write_rows(
        src / "counts.tsv",
        [dict(run=i, feature="x", count=10 + i, sample="s") for i in range(2)],
    )
    tables.write_rows(
        src / "noise_validation.tsv",
        [dict(workflow="W", pool="fixed", outcome="counts", status="warn", ratio=1.6)],
    )
    result = sensitivity.sensitivity(tmp_path / "out", src)
    assert any(
        "W · fixed · counts" in w and "1.6" in w for w in result["summary"]["warnings"]
    )
