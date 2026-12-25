import numpy as np
import pytest

from probe_sequencing import example, study, tables


@pytest.mark.parametrize(
    "x,expected",
    [
        ([[10, 12], [20, 22]], (25, 1, 0, 0.04)),
        ([[10, 20], [20, 10]], (0, 0, 25, "")),
    ],
)
def test_sources(x, expected):
    w = study.weights([0, 1])
    row = study.components(np.array(x), w, w)
    assert tuple(row.values())[1:] == expected


def test_unequal_blocks_and_workflows():
    design = [
        dict(dataset="d", run=i, workflow=w, role="choice")
        for i, w in enumerate("abbc")
    ]
    status = [dict(run=i, status="finished" if i < 3 else "empty") for i in range(4)]
    x = np.array([[0, 0, 1], [4, 0, 1], [8, 0, 2]])
    matrices = {
        i: {
            "final": {
                s: {"a": int(n), "b": 10 - int(n), "Lost": 90}
                for s, n in enumerate(col)
            }
        }
        for i, col in enumerate(x.T)
    }
    blocks = {("d", s): b for s, b in enumerate("abb")}
    rows = list(study.sources(design, status, matrices, blocks, set()))
    rel, count = rows[:2]
    w = np.outer([0.5, 0.25, 0.25], [0.5, 0.25, 0.25])
    mean = (w * x).sum()
    assert len(rows) == 4 and count["detected_runs"] == 2
    assert count["mean"] == mean and rel["mean"] == pytest.approx(mean / 10)
    assert sum(
        count[k] for k in ("sample_variance", "shared_shift", "uneven_shift")
    ) == pytest.approx((w * (x - mean) ** 2).sum())


def test_demo_sources(tmp_path):
    run = example.demo(tmp_path / "out")
    assert len(list(tables.rows(tmp_path / "out/taxon_sources.tsv"))) == 8
    assert "of 4 sequences" in run["summary"]["taxon_headlines"]["Synthetic"]


def test_report_scope(tmp_path):
    run = example.demo(tmp_path / "out")
    text = run["summary"]["studies"]["Synthetic"]["text"]
    assert "same 6 samples 8 ways, using 2 workflows" in text
    assert "No groups supplied" in text
    html = (tmp_path / "out/report.html").read_text(encoding="utf8")
    assert (
        "Read-sampling variation, estimated from split halves" in html
        and "Split noise (pp)" not in html
    )
    assert (
        "of the variance among pipelines" in html
        and "assigned reads per sample" in html
    )


def test_single_sample_group_guidance():
    sections = dict(
        design=[dict(dataset="d", run="a", role="choice", workflow="w")],
        run_status=[dict(run="a", status="finished")],
        sample_metrics=[dict(run="a", sample="s", stage="final", depth=32)],
    )
    scope = study.describe(sections, True, None, None)["d"]
    assert scope["depth"] == 32
    assert (
        "one sample" in scope["text"] and "--case NAME --control NAME" in scope["text"]
    )


def test_grouped_mock_scores_by_matched_setting(tmp_path):
    import json

    from probe_sequencing import sensitivity

    src = tmp_path / "src"
    src.mkdir()
    a, b = "A" * 24, "C" * 24
    tables.write_rows(
        src / "mock_expected.tsv",
        [
            dict(sample="m", reference_id=i, region=f, relative_abundance=v)
            for i, (f, v) in enumerate([(a, 0.3), (a, 0.2), (b, 0.5)])
        ],
    )
    design, counts = [], []
    for i, (k, p) in enumerate([(1, 1), (1, 2), (2, 1), (2, 2), (3, 1)]):
        design.append(
            dict(
                dataset="d",
                workflow="w",
                run=i,
                configuration=json.dumps({"cut": ["w", k], "pool": ["w", p]}),
                role="stress" if i == 4 else "choice",
                reason="synthetic",
            )
        )
        if i == 3:
            continue
        for f, n in [(a, 50 - 10 * i), (b, 50), ("G" * 24, 10 * i), ("Lost", 30)]:
            counts.append(dict(run=i, sample="m", feature=f, count=n))
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    dest = tmp_path / "out"
    sensitivity.sensitivity(dest, src)
    rows = list(tables.rows(dest / "mock_distances.tsv"))
    assert all(r["regions"] == "2" and float(r["reads"]) == 100 for r in rows)
    assert [float(r["distance"]) for r in rows] == pytest.approx([0, 0.1, 0.2])
    means = {
        (r["setting"], r["option"]): float(r["mean_distance"])
        for r in tables.rows(dest / "mock_settings.tsv")
    }
    assert means == pytest.approx(
        {("cut", "1"): 0, ("cut", "2"): 0.2, ("pool", "1"): 0, ("pool", "2"): 0.1}
    )


def test_rare_taxon_counts_once_and_contributes_its_weighted_read_share():
    design = [dict(dataset="D", workflow="A", run=i, role="choice") for i in range(11)]
    status = [dict(run=i, status="finished" if i < 10 else "failed") for i in range(11)]
    # Only the rare feature moves more across pipelines than across samples.
    matrices = {
        i: {
            "final": {
                s: {
                    "rare": int(i == 0),
                    "x": 2000 + s * 1000 - int(i == 0),
                    "y": 8000 - s * 1000,
                }
                for s in (0, 1)
            }
        }
        for i in range(10)
    }
    rows = list(study.sources(design, status, matrices, {}, set()))
    rare = next(
        r for r in rows if r["feature"] == "rare" and r["outcome"] == "composition"
    )
    assert rare["detected_runs"] == 1 and rare["main_runs"] == 10
    assert rare["mean"] == pytest.approx(0.00001)
    text = study.headlines(rows)["D"]
    assert "1 of 3 taxa, holding 0.001% of reads" in text
    assert (
        "0 of these were found by every pipeline. 1 was missed by at least one." in text
    )
