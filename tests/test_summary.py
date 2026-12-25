import json
from itertools import product

import pytest

from probe_sequencing import cli, reports, sensitivity, summary, tables


def make(
    root, name, cut=200, extra=False, fail=False, n=6, grouped=False, contrast=False
):
    src, dest = root / (name + "-inputs"), root / name
    src.mkdir()
    design, counts = [], []
    for i, (a, b) in enumerate(product((0, 1), repeat=2)):
        config = {"truncation": ["DADA2", cut + a * 10], "pool": ["DADA2", b]}
        if extra:
            config["chimera"] = ["DADA2", "fixed"]
        design.append(
            dict(
                dataset=name,
                workflow="DADA2",
                run=str(i),
                configuration=json.dumps(config),
                role="choice",
                reason="Synthetic counts",
            )
        )
        if fail and i == 3:
            continue
        for s in range(n):
            for f, value in {
                "x": 10 + 5 * a + b + s,
                "y": 20 - 5 * a - b,
                "z": 1 + s,
            }.items():
                counts.append(dict(run=i, sample=s, feature=f, count=value))
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    if grouped:
        tables.write_rows(
            src / "groups.tsv",
            [
                dict(dataset=name, sample=s, group="a" if s < n // 2 else "b")
                for s in range(n)
            ],
        )
    sensitivity.sensitivity(
        dest, src, **(dict(case="a", control="b") if contrast else {})
    )
    return dest


def test_three_verified_datasets_and_duplicates(tmp_path):
    a, b, c = [make(tmp_path, name, cut=200 + 20 * i) for i, name in enumerate("abc")]
    dest = tmp_path / "summary"
    assert cli.main(["summarize", str(a), str(b), str(c), str(a), "-o", str(dest)]) == 0
    assert reports.verify(dest)
    data = json.loads((dest / "report.json").read_text())
    assert "relative abundance in 3 of 3 datasets" in data["title"]
    rows = [
        r
        for r in tables.rows(dest / "dataset_summary.tsv")
        if r["outcome"] == "composition" and r["setting"] == "truncation"
    ]
    assert len(rows) == 3
    assert all(
        r["top_in"] == "3"
        and r["top_setting"] == "truncation"
        and r["flags"] == "no noise check"
        for r in rows
    )
    assert float(rows[0]["lowest_pct"]) == pytest.approx(100 * 25 / 26)
    assert rows[0]["highest_pct"] == rows[0]["lowest_pct"]


def test_summary_issues_and_invalid_reports(tmp_path):
    a, b = make(tmp_path, "a"), make(tmp_path, "b", extra=True, fail=True)
    summary.summarize([a, b], tmp_path / "out")
    assert any(
        "different settings lists" in r["flags"] and "failed" in r["flags"]
        for r in tables.rows(tmp_path / "out/checks.tsv")
        if r["dataset"] == "b"
    )
    with (b / "workflow_shares.tsv").open("a") as f:
        f.write("bad")
    with pytest.raises(ValueError, match="changed"):
        summary.summarize([a, b], tmp_path / "bad")
    assert not (tmp_path / "bad").exists()
    with pytest.raises(ValueError, match="incomplete"):
        summary.summarize([tmp_path], tmp_path / "unfinished")


def test_no_comparison_for_single_sample(tmp_path):
    out = make(tmp_path, "single", n=1)
    assert not (out / "taxon_sources.tsv").exists()
    assert "With one sample" in (out / "report.json").read_text()
