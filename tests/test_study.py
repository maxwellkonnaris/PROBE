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
    assert "of 4 taxa" in run["summary"]["taxon_headlines"]["Synthetic"]


def test_report_scope(tmp_path):
    run = example.demo(tmp_path / "out")
    text = run["summary"]["studies"]["Synthetic"]["text"]
    assert "same 6 samples 8 ways, using 2 workflows" in text
    assert "No groups supplied" in text
    html = (tmp_path / "out/report.html").read_text()
    assert "Expected from chance" in html and "Split noise (pp)" not in html
    assert "Settings matter more" in html and "assigned reads per sample" in html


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
