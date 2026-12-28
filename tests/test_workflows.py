import json
from collections import defaultdict

import pytest

from probe_sequencing import aldex, pipelines, reports, sensitivity, tables, workflows

np = pytest.importorskip("numpy")


def test_workflow_variance_identity():
    # A has two levels. B has a 2x2 interaction. Equal workflow weights.
    groups = {"A": [0, 1], "B": [2, 3, 4, 5]}
    configs = [{"pool": v} for v in (0, 1)] + [
        {"id": i, "cut": j} for i in range(2) for j in range(2)
    ]
    values = np.array([0.0, 2.0, 4.0, 6.0, 6.0, 4.0])
    by = {
        (r["workflow"], r["source"]): r
        for r in workflows.partition(np.outer(values, values), groups, configs)
    }
    assert by["All", "Between workflows"]["variance"] == pytest.approx(4)
    assert by["All", "Within workflows"]["variance"] == pytest.approx(1)
    assert by["A", "pool"]["share_pct"] == pytest.approx(100)
    assert by["B", "Interactions"]["share_pct"] == pytest.approx(100)
    assert by["B", "id"]["variance"] == pytest.approx(0)
    assert all(
        r["share_pct"] == ""
        for r in workflows.partition(np.zeros((6, 6)), groups, configs)
    )


@pytest.mark.parametrize("metric", ["counts", "depth"])
@pytest.mark.parametrize("start, size", [(100_000_000, 2), (20_000_000, 3)])
def test_one_read_setting_change_survives_large_workflow_difference(metric, start, size):
    from probe_sequencing import joint

    rows = [{"a": n, "b": 5} for n in [1, *range(start, start + size)]]
    configs = [{"cut": i} for i in range(len(rows))]
    expected = (size**2 - 1) / 12  # Population variance of consecutive integers.
    for order in (list(range(len(rows))), list(reversed(range(len(rows))))):
        groups = {"X": [order[0]], "Y": order[1:]}
        gram, _ = joint.sample_grams([rows[i] for i in order], ["a", "b"], [], metric)
        values = {
            (r["workflow"], r["source"]): r["variance"]
            for r in workflows.partition(gram, groups, configs)
        }
        assert values["Y", "cut"] == pytest.approx(expected)
        assert values["Y", "Interactions"] == pytest.approx(0)
        assert values["All", "Within workflows"] == pytest.approx(expected / 2)


def fixture(src, fail=False, halves=False):
    src.mkdir()
    design = []
    counts = []
    for run, w, key, value, n in [
        ("A", "one", "pool", 0, 2),
        ("B", "one", "pool", 1, 4),
        ("C", "two", "identity", 97, 10),
        ("D", "two", "identity", 99, 12),
        ("S", "one", "pool", 2, 100000),
    ]:
        design.append(
            dict(
                run=run,
                dataset="D",
                workflow=w,
                step="joint",
                background=run,
                tool=w,
                setting=value,
                configuration=json.dumps({key: [w, value]}),
                role="stress" if run == "S" else "choice",
                reason="Predeclared test",
            )
        )
        if fail and run == "B":
            continue
        for i in range(6):
            counts.append(dict(run=run, sample=str(i), feature="X", count=n))
            counts.append(
                dict(run=run, sample=str(i), feature="rare", count=int(i == 0))
            )
    if halves:
        for row in list(design):
            if row["role"] == "stress":
                continue
            for role in ("half1", "half2"):
                run = row["run"] + role
                design.append(dict(row, run=run, role=role))
                for c in list(counts):
                    if c["run"] == row["run"]:
                        counts.append(
                            dict(
                                c, run=run, count=(c["count"] + (role == "half1")) // 2
                            )
                        )
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    tables.write_rows(
        src / "groups.tsv",
        [dict(dataset="D", sample=i, group="a" if i < 3 else "b") for i in range(6)],
    )


@pytest.mark.parametrize("halves", [False, True])
def test_nested_import_retains_stress_and_rare(tmp_path, monkeypatch, halves):
    src = tmp_path / "inputs"
    fixture(src, halves=halves)
    dest = tmp_path / "out"
    monkeypatch.setattr(aldex, "runtime", lambda: "fixture")

    def fit(features, names, values, *args):
        return (
            [
                dict(
                    feature=f,
                    mean_log2_effect=1,
                    p_adj_bh=0.01 if f == "X" or max(values[0]) > 5 else 0.8,
                )
                for f in features
            ],
            None,
            None,
        )

    monkeypatch.setattr(aldex, "compare", fit)
    sensitivity.sensitivity(dest, src, case="b", control="a")
    assert (dest / "native_counts.tsv").read_bytes() == (
        src / "counts.tsv"
    ).read_bytes()
    assert {r["run"] for r in tables.rows(dest / "taxon_profiles.tsv")} == set("ABCD")
    assert {
        r["run"]
        for r in tables.rows(dest / "counts.tsv")
        if r["feature"] == "rare" and "half" not in r["run"]
    } == set("ABCDS")
    if halves:
        effects = list(tables.rows(dest / "pipeline_effects.tsv", ["zero_group"]))
        assert {r["role"] for r in effects} == {"choice", "half1", "half2"}
        assert all(not r["zero_group"] for r in effects if r["role"] != "choice")
    shares = defaultdict(list)
    for r in tables.rows(dest / "workflow_shares.tsv"):
        if r["workflow"] == "All":
            shares[r["outcome"]].append(r)
    assert float(shares["counts"][0]["variance"]) == pytest.approx(16)
    assert float(shares["findings"][0]["share_pct"]) == pytest.approx(100)
    assert bool(shares["findings"][0]["split_variance"]) == halves
    assert {
        r["feature"]
        for r in tables.rows(dest / "conclusions.tsv")
        if int(r["significant"]) == 4
    } == {"X"}
    assert reports.verify(dest)["verified"] > 0


def test_missing_main_result_keeps_surviving_configurations(tmp_path):
    fixture(tmp_path / "inputs", True)
    result = sensitivity.sensitivity(tmp_path / "out", tmp_path / "inputs")
    assert result["summary"]["failed"] == 1
    assert any("excluded" in s for s in result["summary"]["warnings"])
    shares = list(tables.rows(tmp_path / "out/workflow_shares.tsv"))
    assert {r["workflow"] for r in shares} == {"All", "one", "two"}
    assert float(shares[0]["variance"]) == pytest.approx(20.25)
    x = next(
        r
        for r in tables.rows(tmp_path / "out/cell_variability.tsv")
        if r["feature"] == "X"
    )
    assert float(x["count_mean"]) == 6.5
    assert float(x["count_variance"]) == 20.75
    assert json.loads(x["count_workflow_means"]) == {"one": 2, "two": 11}
    assert {r["run"] for r in tables.rows(tmp_path / "out/taxon_profiles.tsv")} == {
        "A",
        "C",
        "D",
    }
    assert all(r["share_pct"] == "" for r in shares if r["workflow"] == "one")
    assert any(
        r["source"] == "identity" and float(r["mean_change"]) == pytest.approx(2)
        for r in shares
    )
    assert all(r["split_variance"] == "" for r in shares)
    assert {
        r["workflow"] for r in tables.rows(tmp_path / "out/workflow_omissions.tsv")
    } == {"two"}


def test_finished_findings_exclude_failure_and_split_controls(tmp_path, monkeypatch):
    src, dest = tmp_path / "inputs", tmp_path / "out"
    fixture(src, fail=True, halves=True)
    monkeypatch.setattr(aldex, "runtime", lambda: "fixture")

    def fit(features, *args):
        return (
            [dict(feature=f, mean_log2_effect=1, p_adj_bh=0.01) for f in features],
            {},
            [],
        )

    monkeypatch.setattr(aldex, "compare", fit)
    sensitivity.sensitivity(dest, src, case="b", control="a")
    bounds = list(tables.rows(dest / "effect_bounds.tsv"))
    assert bounds and all(r["finished"] == r["tested"] == "3" for r in bounds)
    assert {r["run"] for r in tables.rows(dest / "specifications.tsv")} == {
        "A",
        "C",
        "D",
    }
    stable = list(tables.rows(dest / "conclusions.tsv"))
    assert {r["feature"] for r in stable} == {"X", "rare"}
    for row in stable:
        assert row["conclusion"] == "Direction and BH significance retained"
        assert row["significant"] == row["finished"] == "3"
        assert row["failed"] == "1"


def test_partial_factorial_keeps_all_finished_cells_and_controls(tmp_path):
    src = tmp_path / "inputs"
    fixture(src, fail=True, halves=True)
    design = list(tables.rows(src / "design.tsv"))
    counts = list(tables.rows(src / "counts.tsv"))
    for row in list(design):
        if row["role"] == "stress":
            row["configuration"] = json.dumps({"cut": ["one", 0], "pool": ["one", 2]})
            continue
        if row["workflow"] != "one":
            continue
        cfg = json.loads(row["configuration"])
        row["configuration"] = json.dumps(dict(cfg, cut=["one", 0]))
        run = row["run"] + "long"
        design.append(
            dict(row, run=run, configuration=json.dumps(dict(cfg, cut=["one", 1])))
        )
        for i in range(6):
            counts.append(
                dict(
                    run=run,
                    sample=str(i),
                    feature="X",
                    count=8 if run.startswith("A") else 13,
                )
            )
    src = tmp_path / "partial"
    src.mkdir()
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    dest = tmp_path / "out"
    sensitivity.sensitivity(dest, src)
    rows = [
        r
        for r in tables.rows(dest / "workflow_shares.tsv")
        if r["workflow"] == "one" and r["outcome"] == "counts"
    ]
    assert {r["source"] for r in rows} == {"cut", "pool", "Residual"}
    assert sum(float(r["share_pct"]) for r in rows) == pytest.approx(100)
    assert all(r["split_variance"] != "" for r in rows)
    assert {r["run"] for r in tables.rows(dest / "taxon_profiles.tsv")} == {
        "A",
        "Along",
        "Blong",
        "C",
        "D",
    }


def test_confounded_survivors_have_no_setting_winner():
    configs = [{"cut": ("a", i), "pool": ("a", i)} for i in (0, 1)]
    rows = list(workflows.partition(np.eye(2), {"A": [0, 1]}, configs))
    assert rows[-1]["source"] == "Unresolved"
    assert rows[-1]["share_pct"] == 100


def test_native_plan_checks_pair_geometry_without_running_tools(tmp_path, monkeypatch):
    src = tmp_path / "inputs"
    src.mkdir()
    for k in (1, 2):
        (src / f"S_R{k}.fastq").write_text(
            f"@r/{k}\n" + "ACGT" * 25 + "\n+\n" + "I" * 80 + "#" * 20 + "\n"
        )

    def forbid(*args):
        raise AssertionError("Planning must not run a tool")

    monkeypatch.setattr(workflows, "execute", forbid)
    for length, match in [(None, "amplicon-length"), (189, "overlap")]:
        with pytest.raises(ValueError, match=match):
            sensitivity.sensitivity(
                tmp_path / "bad",
                src,
                workflows=True,
                amplicon_length=length,
                plan_only=True,
            )
    short = tmp_path / "short"
    sensitivity.sensitivity(
        short, src, workflows=True, amplicon_length=181, plan_only=True
    )
    assert (
        "19 bases" in next(iter(tables.rows(short / "sampling.tsv")))["overlap_warning"]
    )
    with pytest.raises(ValueError, match="exceeds --max-pipelines"):
        sensitivity.sensitivity(
            tmp_path / "bad",
            src,
            workflows=True,
            amplicon_length=140,
            plan_only=True,
            max_pipelines=2,
        )
    dest = tmp_path / "plan"
    sensitivity.sensitivity(
        dest, src, workflows=True, amplicon_length=140, plan_only=True
    )
    levels = list(tables.rows(dest / "workflows.tsv"))
    assert all(r["source"] and r["reason"] for r in levels)
    assert {r["value"] for r in levels if r["setting"] == "truncation"} == {
        "80:80",
        "100:100",
    }
    assert [
        r["value"]
        for r in levels
        if r["setting"] == "minsize" and r["workflow"] == "UNOISE"
    ] == ["8", "4", "10"]
    assert not any(r["role"] == "stress" for r in tables.rows(dest / "design.tsv"))
    assert {
        r["setting"]: r["value"]
        for r in levels
        if r["setting"].startswith("assignment") and r["tier"] == "main"
    } == {"assignment_identity": "0.97", "assignment_search": "best"}
    assert reports.verify(dest)["verified"] > 0
    (src / "workflows.tsv").write_text(
        "workflow\tsetting\tvalue\treason\tsource\ttier\nUNOISE\talpha\t3\tcheck\tstudy plan\tstress\n"
    )
    with pytest.raises(ValueError, match="Unsupported value"):
        sensitivity.sensitivity(
            tmp_path / "alternative",
            src,
            workflows=True,
            amplicon_length=140,
            plan_only=True,
        )


def test_typical_quality_and_stress_only(tmp_path):
    src = tmp_path / "study"
    src.mkdir()
    for i, n in enumerate((60, 100, 100)):
        (src / f"x{i}.fq").write_text(
            "@read\n" + "A" * 130 + "\n+\n" + "I" * n + "#" * (130 - n) + "\n"
        )
    inventory = []
    _, runs, levels, _ = workflows.plan(
        src,
        dict(
            dada2=True, vsearch=False, amplicon_length=None, seed=3, max_pipelines=4096
        ),
        inventory,
    )
    assert [r["early_decline"] for r in inventory] == [True, False, False]
    assert [
        r["value"]
        for r in levels
        if r["setting"] == "truncation" and r["tier"] == "main"
    ] == ["100", "80", "120"]
    assert all(
        json.loads(r["configuration"])["truncation"][1] != "0"
        for r in runs
        if r["role"] != "stress"
    )
    assert len([r for r in runs if r["role"] == "half1"]) == 1


def test_genus_collapses_different_labels_and_preserves_half_checks(tmp_path):
    src = tmp_path / "import"
    src.mkdir()
    design = []
    counts = []
    for tool in ("A", "B"):
        for value in (1, 2):
            for role in ("choice", "half1", "half2"):
                run = f"{tool}{value}{role}"
                design.append(
                    dict(
                        dataset="D",
                        workflow=tool,
                        configuration=json.dumps({"cut": [tool, value]}),
                        run=run,
                        role=role,
                        reason="test",
                    )
                )
                n = (
                    10 * value
                    if role == "choice"
                    else 5 * value + (1 if role == "half1" else -1)
                )
                counts.append(dict(run=run, sample="S", feature=tool, count=n))
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    (src / "genus.tsv").write_text("feature\tgenus\nA\tgen\nB\tgen\n")
    dest = tmp_path / "out"
    sensitivity.sensitivity(dest, src)
    shares = list(tables.rows(dest / "workflow_shares.tsv"))
    between = {
        r["dataset"]: float(r["variance"])
        for r in shares
        if r["outcome"] == "counts" and r["source"] == "Between workflows"
    }
    assert between["D"] > 0 and between["D · genus"] == pytest.approx(0)
    assert all(r["split_variance"] != "" for r in shares)
    assert {r["feature"] for r in tables.rows(dest / "genus_counts.tsv")} == {"gen"}
    tables.write_rows(
        src / "run_status.tsv",
        [dict(run="A1half1", status="failed", reason="control lost")],
    )
    partial = tmp_path / "partial"
    sensitivity.sensitivity(partial, src)
    recheck = list(tables.rows(partial / "workflow_shares.tsv"))
    assert all((r["split_variance"] != "") == (r["workflow"] == "B") for r in recheck)
    assert {r["workflow"] for r in recheck} == {"A", "B", "All"}
    assert {r["feature"] for r in tables.rows(dest / "native_counts.tsv")} == {"A", "B"}
    assert reports.verify(dest)["verified"] > 0


def test_fragment_accounting_uses_real_ids():
    out = defaultdict(list)
    configs = [{"x": ("w", "a")}, {"x": ("w", "b")}]
    traces = {
        "a": (["Lost", "f", "g"], {"s": [1, 1, 2]}),
        "b": (["Lost", "g"], {"s": [0, 1, 1]}),
    }
    workflows.matched_changes(
        "D",
        ["a", "b"],
        configs,
        {"w": [0, 1]},
        [{"s": {"f": 2, "g": 1}}, {"s": {"g": 2}}],
        ["s"],
        [1],
        traces,
        out,
    )
    assert {(r["fate"], r["destination"], r["reads"]) for r in out["read_fates"]} == {
        ("removed", "Lost", 1),
        ("reassigned", "g", 1),
    }


def test_replay_freezes_verified_genus_assignments(tmp_path, monkeypatch):
    src = tmp_path / "study"
    fixture(src)
    (src / "genus.fa").write_text(">example\nACGT\n")
    monkeypatch.setattr(sensitivity, "runtime", lambda options: {})
    fixed = tmp_path / "map.tsv"
    fixed.write_text("feature\tgenus\nX\tAlpha\nrare\tBeta\n")
    original = workflows.genus_tables
    calls = []

    def classify(folder, native, opts, verified_genus=None):
        calls.append(verified_genus)
        return original(folder, native, opts, verified_genus or fixed)

    monkeypatch.setattr(workflows, "genus_tables", classify)
    first, second = tmp_path / "first", tmp_path / "second"
    sensitivity.sensitivity(first, src)
    pipelines.replay(first, second, inputs=src)
    assert calls == [None, first / "genus_map.tsv"]
    assert (first / "genus_counts.tsv").read_bytes() == (
        second / "genus_counts.tsv"
    ).read_bytes()


def test_workflow_curve_and_cells_in_chrome(tmp_path, monkeypatch):
    import shutil
    import subprocess

    chrome = shutil.which("google-chrome") or shutil.which("chromium")
    if not chrome:
        pytest.skip("Chrome or Chromium required")
    folder, dest = tmp_path / "input", tmp_path / "report"
    fixture(folder, fail=True)
    monkeypatch.setattr(aldex, "runtime", lambda: "fixture")

    def fit(features, *args):
        return (
            [dict(feature=f, mean_log2_effect=-0.5, p_adj_bh=0.01) for f in features],
            {},
            [],
        )

    monkeypatch.setattr(aldex, "compare", fit)
    sensitivity.sensitivity(dest, folder, case="b", control="a")
    url = (dest / "report.html").as_uri() + "#dataset=D&taxon=X"
    dom = subprocess.run(
        [
            chrome,
            "--headless",
            "--disable-gpu",
            "--disable-background-networking",
            f"--user-data-dir={tmp_path / 'profile'}",
            "--dump-dom",
            url,
        ],
        capture_output=True,
        check=True,
        timeout=45,
    )
    page = dom.stdout.decode().split("<script>")[0]
    assert "ALDEx3 specification curve" in page
    assert "Feature variation by sample" in page
    assert "Count range" in page and "Relative abundance range" in page
    assert "Usable splits" in page and "Fewer than 10 reference features" in page
    assert "Significant in 3 of 3 finished runs" in page
    assert "across 3 of 3 finished runs with usable tests" in page


@pytest.mark.parametrize("extra", ["Swarm", "mothur", "Deblur"])
def test_additive_workflows_and_only(tmp_path, extra, capsys):
    src = tmp_path / "library"
    src.mkdir()
    for k in (1, 2):
        (src / f"S_R{k}.fastq").write_text(
            f"@r/{k}\n" + "ACGT" * 30 + "\n+\n" + "I" * 120 + "\n"
        )

    def plan(name, **kw):
        dest = tmp_path / name
        sensitivity.sensitivity(
            dest,
            src,
            workflows=True,
            amplicon_length=170,
            dataset_name="Two wells",
            plan_only=True,
            **kw,
        )
        design = list(tables.rows(dest / "design.tsv"))
        assert {r["dataset"] for r in design} == {"Two wells"}
        return {r["workflow"] for r in design}

    assert plan("full", **{extra.lower(): True}) == set(workflows.NAMES)
    assert plan("subset", only=["otu", extra]) == {"OTU", extra}
    assert "Skipped: DADA2, UNOISE" in capsys.readouterr().err
    with pytest.raises(ValueError, match="Choose --only"):
        plan("bad", only=["other"])


def test_progress_includes_failed_runs(capsys, monkeypatch):
    times = iter([0, 10, 25])
    monkeypatch.setattr(workflows.time, "monotonic", lambda: next(times))
    rows = [dict(workflow="OTU", run=str(i)) for i in range(2)]
    assert list(workflows.progress(rows)) == rows
    output = capsys.readouterr().err
    assert "1/2 runs finished" in output and "0m 10s" in output
    assert "2/2 runs finished" in output and "0m 00s" in output
