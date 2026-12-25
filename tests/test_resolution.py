import json
import shutil

import pytest

from probe_sequencing import resolution, sensitivity, tables


@pytest.mark.skipif(not shutil.which("vsearch"), reason="needs VSEARCH")
def test_merge_preserves_depth_and_recomputes_controls(tmp_path):
    src = tmp_path / "input"
    src.mkdir()
    c = "ACGT" * 25
    b = c[:50] + "A" + c[51:]
    other = "G" * 100
    design, counts = [], []
    for k in [0, 1]:
        for role in ["choice", "half1", "half2"]:
            run = f"{k}-{role}"
            design.append(
                dict(
                    dataset="test",
                    workflow="w",
                    run=run,
                    role=role,
                    configuration=json.dumps({"cut": ["w", k]}),
                    reason="test",
                )
            )
            for sample in ["s", "t"]:
                profile = {b: 7, c: 8} if not k else {c: 15}
                if role == "half1":
                    profile = {b: 3, c: 4} if not k else {c: 7}
                if role == "half2":
                    profile = {b: 4, c: 4} if not k else {c: 8}
                for f, n in profile.items():
                    counts.append(dict(run=run, sample=sample, feature=f, count=n))
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    dest = tmp_path / "report"
    sensitivity.sensitivity(dest, src)

    def shares(prefix):
        return next(
            r
            for r in tables.rows(dest / (prefix + "workflow_shares.tsv"))
            if r["outcome"] == "counts" and r["source"] == "cut"
        )

    assert float(shares("")["variance"]) > 0
    merged = shares("merged_")
    assert all(
        float(merged[k]) == 0 for k in ("variance", "mean_change", "split_variance")
    )
    result = list(tables.rows(dest / "merged_counts.tsv"))
    assert len(result) == 12 and {r["feature"] for r in result} == {c}
    assert {float(r["count"]) for r in result} == {7, 8, 15}
    (missing,) = tables.rows(dest / "merged_missing.tsv")
    assert missing["status"] == "merged into " + c and missing["feature"] == b
    assert len(list(tables.rows(dest / "merged_taxon_sources.tsv"))) == 2
    assert resolution.cluster({b: b, c: c, other: other}, {b: 10, c: 100}, 1) == {
        b: c,
        c: c,
        other: other,
    }
