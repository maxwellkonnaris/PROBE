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
    assert damage([80, 100, 0], [30, 12, 11], 0.6, 0.4)
    assert damage([80, 100, 10], [30, 12, 11], 0.6, 0.4)
    assert not damage([80, 100, 11], [30, 12, 11], 0.6, 0.4)
    assert not damage([80, 100, 0], [30, 20, 12], 0.6, 0.4)
    assert not damage([80, 100, 0], [30, 12, 11], 0.3, 0.7)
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


def test_damage_records_zero_and_uses_measured_length(tmp_path, monkeypatch):
    import json
    from types import SimpleNamespace

    from validation import check

    def execute(libs, plan, opts, *args):
        assert opts["damage_check"]
        matrices = {}
        for r, n in zip(plan, (80, 82, 98, 100, 0, 0)):
            profile = {"A" * 250: n - 1, "G" * 265: 1} if n else {"Lost": 100}
            matrices[r["run"]] = {"final": {"s": profile}}
        return matrices, [], {}, {}

    monkeypatch.setattr(check.workflows, "execute", execute)
    args = SimpleNamespace(
        check="damage",
        cuts=["180:160", "150:115", "145:115"],
        amplicon_length=280,
        output=tmp_path,
    )
    base = dict(
        workflow="DADA2",
        step="joint",
        configuration=json.dumps(
            {"truncation": ["DADA2", "180:160"], "max_ee": ["DADA2", "2:2"]}
        ),
    )
    result = check.compare(args, {}, [{"Fastq2": "mate", "Accession": "s"}], [], base)
    assert result[0]["status"] == "pass"
    rows = list(tables.rows(tmp_path / "retention.tsv"))
    assert rows[-1]["retained"] == "0" and rows[-1]["overlap"] == "10"
    assert rows[-1]["typical_length"] == "250"
