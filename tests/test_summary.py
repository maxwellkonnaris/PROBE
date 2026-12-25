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


def test_study_views_in_browser(tmp_path, monkeypatch):
    import shutil
    import subprocess

    from probe_sequencing import aldex, example, workbench

    chrome = shutil.which("google-chrome") or shutil.which("chromium")
    if not chrome:
        pytest.skip("Chrome or Chromium required for rendered reports")
    monkeypatch.setattr(aldex, "runtime", lambda: {})
    monkeypatch.setattr(
        aldex,
        "compare",
        lambda features, *args: (
            [dict(feature=f, mean_log2_effect=0, p_adj_bh=1) for f in features],
            {},
            [],
        ),
    )
    demo = tmp_path / "demo"
    example.demo(demo)
    a = make(tmp_path, "single", n=1)
    b = make(tmp_path, "groups", grouped=True)
    c = make(tmp_path, "tested", grouped=True, contrast=True)
    dest = tmp_path / "summary"
    job = workbench.prepare(
        tmp_path,
        dict(
            command="summarize",
            arguments=dict(
                directories=["single", "groups", "tested"], output="summary"
            ),
        ),
    )
    cli.dispatch(job)
    for folder, phrases in [
        (
            demo,
            [
                "We processed the same 6 samples 8 ways, using 2 workflows.",
                "No groups supplied",
                "of the variance among pipelines",
                "Read-sampling variation, estimated from split halves",
                "Pipeline / sample variance",
            ],
        ),
        (a, ["With one sample", "Unavailable"]),
        (b, ["Findings were not tested", "--case NAME"]),
        (c, ["ALDEx3 tested a versus b in 4 of 4", "Effect on findings"]),
        (dest, ["Cut length was the top DADA2", "3 of 3 datasets", "Setting ranges"]),
    ]:
        dom = (
            subprocess.run(
                [
                    chrome,
                    "--headless",
                    "--disable-gpu",
                    "--disable-background-networking",
                    f"--user-data-dir={tmp_path / 'profile'}",
                    "--dump-dom",
                    (folder / "report.html").as_uri()
                    + ("#dataset=Synthetic&taxon=Maple" if folder == demo else ""),
                ],
                capture_output=True,
                check=True,
                timeout=45,
            )
            .stdout.decode()
            .split("<script>")[0]
        )
        for phrase in phrases:
            assert phrase in dom, (folder.name, phrase)


def test_constant_outcomes_are_not_review_items(tmp_path):
    report = make(tmp_path, "constant-depth")
    dest = tmp_path / "out"
    summary.summarize([report], dest)
    constant = {"depth", "zeros", "richness", "detection"}
    details = list(tables.rows(dest / "dataset_summary.tsv"))
    assert {
        r["outcome"] for r in details if r["top_setting"] == "no variation"
    } == constant
    assert not any(r["outcome"] in constant for r in tables.rows(dest / "checks.tsv"))


def test_single_setting_cannot_win_headline(tmp_path):
    folder = tmp_path / "input"
    folder.mkdir()
    tables.write_rows(
        folder / "design.tsv",
        [
            dict(
                dataset="D",
                workflow="Single",
                run=i,
                role="choice",
                reason="test",
                configuration=json.dumps({"cut": ["a", i], "fixed": ["a", 1]}),
            )
            for i in (1, 2)
        ],
    )
    tables.write_rows(
        folder / "counts.tsv",
        [
            dict(run=i, sample="s", feature=f, count=v)
            for i in (1, 2)
            for f, v in [("x", i), ("y", 5)]
        ],
    )
    report = tmp_path / "one"
    sensitivity.sensitivity(report, folder)
    dest = tmp_path / "summary"
    summary.summarize([report], dest)
    assert "No unique leader" in json.loads((dest / "report.json").read_text())["title"]
    assert any(
        r["top_setting"] == "cut" for r in tables.rows(dest / "dataset_summary.tsv")
    )


def test_no_variation_does_not_prompt_review(tmp_path):
    first = make(tmp_path, "base")
    src = tmp_path / "constant"
    src.mkdir()
    tables.write_rows(src / "design.tsv", list(tables.rows(first / "design.tsv")))
    rows = list(tables.rows(first / "counts.tsv"))
    for r in rows:
        r["count"] = 10
    tables.write_rows(src / "counts.tsv", rows)
    run = tmp_path / "run"
    sensitivity.sensitivity(run, src)
    dest = tmp_path / "summary"
    summary.summarize([run], dest)
    assert not (dest / "checks.tsv").exists()
    assert "Review flags" not in (dest / "report.html").read_text(encoding="utf8")
    assert {r["top_setting"] for r in tables.rows(dest / "dataset_summary.tsv")} == {
        "no variation"
    }
