"""Synthetic checks for the reduced native workflow design."""

import json
import math
from collections import Counter
from itertools import product

from probe_sequencing import cleanup, experiment, sensitivity, stages, tables, workflows


def test_balanced_mixed_set():
    for sizes in product(range(1, 6), repeat=3):
        menu = {k: list(range(n)) for k, n in zip("abc", sizes)}
        for seed in (42, 77, 90):
            draw = experiment.mixed(menu, seed, "DADA2")
            assert draw == experiment.mixed(menu, seed, "DADA2")
            assert len(set(draw)) == len(draw) == min(16, math.prod(sizes))
            for column in zip(*draw):
                counts = Counter(column).values()
                assert max(counts) - min(counts) <= 1
    assert draw != experiment.mixed(menu, 41, "DADA2")


def v4(path):
    path.mkdir()
    for s in ("red", "blue", "green", "orange"):
        for k in (1, 2):
            (path / f"{s}_R{k}.fq").write_text(
                "".join(
                    f"@r{i}/{k}\n" + "A" * 230 + "\n+\n" + "I" * 230 + "\n"
                    for i in range(10)
                )
            )


def test_budget_coverage_and_controls(tmp_path, capsys):
    folder = tmp_path / "reads"
    v4(folder)
    dest = tmp_path / "plan"
    sensitivity.sensitivity(
        dest, folder, workflows=True, plan_only=True, amplicon_length=253, seed=42
    )
    rows = list(tables.rows(dest / "design.tsv"))
    coverage = list(tables.rows(dest / "coverage.tsv"))
    assert coverage and all(
        set(r) == {"step", *workflows.NAMES} and all(r.values()) for r in coverage
    )
    assert "no chimera reference supplied" in next(
        r["OTU"] for r in coverage if r["step"] == "chimera"
    )
    assert set(r["step"] for r in coverage) >= {
        r["setting"]
        for r in tables.rows(dest / "workflow_levels.tsv")
        if r["tier"] == "main"
    }
    log = capsys.readouterr().err
    budget = list(tables.rows(dest / "workflow_plan.tsv"))
    assert len(budget) == 6
    for line in budget:
        w = line["workflow"]
        selected = [r for r in rows if r["workflow"] == w]
        assert f"{w}: {len(selected)} runs" in log and "estimate" in log
        assert (
            len(selected)
            == int(line["planned"])
            == sum(
                int(line[k])
                for k in ("standard", "mixed", "alternatives", "halves", "lulu")
            )
            - int(line["reused"])
        )
        (base,) = [r for r in selected if r["baseline"] == "True"]
        halves = [r for r in selected if r["role"].startswith("half")]
        assert len(halves) == 2 and all(
            r["configuration"] == base["configuration"] for r in halves
        )
        assert len(set(r["configuration"] for r in selected)) == len(selected) - 2
        cfg = json.loads(base["configuration"])
        for r in selected:
            if r["comparison"] and r is not base:
                other = json.loads(r["configuration"])
                assert [k for k in cfg if cfg[k] != other[k]] == [r["comparison"]]
        for k in cfg:
            freq = Counter(
                json.loads(r["configuration"])[k][1]
                for r in selected
                if r["role"] == "choice"
            )
            assert max(freq.values()) - min(freq.values()) <= 1


def test_standard_contrasts_separate_from_mixed(tmp_path, monkeypatch):
    folder = tmp_path / "reads"
    v4(folder)
    monkeypatch.setattr(cleanup, "preflight", lambda *a: [])
    monkeypatch.setattr(sensitivity, "runtime", lambda *a: {})
    monkeypatch.setattr(cleanup, "r_filter", lambda counts, *a: counts)
    calls = []

    def native(w, libs, cfg, opts, tmp, assign):
        calls.append(opts["run"])
        n = 2 if cfg["max_diffs"] == "10" else 1
        counts = {}
        for lib in libs:
            s = lib["Accession"]
            counts[s] = Counter({"A" * 80: n, "C" * 80: 4 - n})
            if assign:
                for i in range(4):
                    assign(s, i, ("A" if i < n else "C") * 80)
        return counts, {s: {} for s in counts}

    monkeypatch.setattr(workflows, "native", native)
    dest = tmp_path / "report"
    sensitivity.sensitivity(
        dest, folder, workflows=True, only=["UNOISE"], amplicon_length=253, seed=42
    )
    plan = next(tables.rows(dest / "workflow_plan.tsv"))
    assert len(calls) == int(plan["planned"]) - int(plan["native_reused"])
    assert len(list(tables.rows(dest / "standard_splits.tsv"))) == 4
    from probe_sequencing import summary

    assert all(r["standard_checked"] for r in next(summary.datasets([dest]))[5])
    if (dest / "merged_counts.tsv").exists():
        assert len(list(tables.rows(dest / "merged_standard_splits.tsv"))) == 4
    cells = list(tables.rows(dest / "cell_variability.tsv"))
    assert cells and all(
        r["finished"] == "16" and r["usable_splits"] == "1" for r in cells
    )
    rows = [r for r in tables.rows(dest / "effect_points.tsv") if r["panel"] == "b"]
    assert {r["comparison"] for r in rows} == {
        "max_diffs",
        "max_ee",
        "minsize",
        "mapping_input",
    }
    assert all(
        float(r["difference_pct"]) == (25 if r["comparison"] == "max_diffs" else 0)
        for r in rows
    )
    assert all(
        not r["split_variance"] for r in tables.rows(dest / "workflow_shares.tsv")
    )
    assert any(int(r["reused"]) for r in tables.rows(dest / "stages.tsv"))
    assert not (dest / "stages").exists()
    assert len(list(tables.rows(dest / "lulu_comparison.tsv"))) == 4


def test_command_cache_tracks_inputs_and_settings(tmp_path):
    store = stages.Store(tmp_path, tmp_path, dict(seed=1, threads=1))
    calls = []
    for i, (content, level) in enumerate(
        [("abc", 1), ("abc", 1), ("xyz", 1), ("xyz", 2)]
    ):
        work = tmp_path / str(i)
        work.mkdir()
        (work / "in").write_text(content)

        def run():
            calls.append(i)
            (work / "out").write_text(content + str(level))

        store.command(
            [
                "vsearch",
                "--fastq_filter",
                "in",
                "--fastq_maxee",
                str(level),
                "--fastqout",
                "out",
            ],
            work,
            run,
        )
        assert (work / "out").read_text() == content + str(level)
    assert calls == [0, 2, 3]


def test_minimax_linkage():
    import random

    assert experiment.linkage([(0, 0), (1, 1)]) == 1
    assert experiment.linkage(list(product(range(2), repeat=2))) == 0
    menu = dict(a=[1, 2, 3], b=[1, 2, 3], c=[0, 1], d=[1, 2, 3, 4])
    rng = random.Random("42:trial")
    candidates = [experiment._draw(menu, rng) for _ in range(500)]
    assert experiment.mixed(menu, 42, "trial") == min(
        candidates, key=experiment.linkage
    )


def test_failed_sample_retains_all_workflows_and_excludes_disastrous_run(tmp_path):
    folder = tmp_path / "study"
    folder.mkdir()
    design, counts = [], []
    for i, w in enumerate(workflows.NAMES):
        for level in range(2):
            run = w + str(level)
            design.append(
                dict(
                    run=run,
                    dataset="trial",
                    role="choice",
                    workflow=w,
                    step="joint",
                    reason="test",
                    configuration=json.dumps({"level": [w, level]}),
                )
            )
            for sample in ["thin", "red", "blue", "green"]:
                n = 10
                if sample == "thin":
                    n = 0 if i < 2 or level else 1
                if run == "OTU1" and sample != "blue":
                    n = 0
                counts.append(dict(run=run, sample=sample, feature="X", count=n))
    tables.write_rows(folder / "design.tsv", design)
    tables.write_rows(folder / "counts.tsv", counts)
    dest = tmp_path / "report"
    sensitivity.sensitivity(dest, folder)
    status = list(tables.rows(dest / "workflow_status.tsv"))
    assert {r["workflow"] for r in status if int(r["finished"])} == set(workflows.NAMES)
    audit = list(tables.rows(dest / "comparison_exclusions.tsv"))
    assert [(r["sample"], r["run"]) for r in audit] == [("", "OTU1"), ("thin", "")]
    assert audit[1]["lost_pipelines"] == "7"
    assert {r["sample"] for r in tables.rows(dest / "cell_variability.tsv")} == {
        "red",
        "blue",
        "green",
    }
    assert "thin" in (dest / "native_counts.tsv").read_text()
    assert "PROBE rule" in (dest / "report.json").read_text()


def test_keep_stages_and_isolate_lulu(tmp_path, monkeypatch):
    folder = tmp_path / "reads"
    v4(folder)
    monkeypatch.setattr(cleanup, "preflight", lambda *a: [])
    monkeypatch.setattr(sensitivity, "runtime", lambda *a: {})

    def native(w, libs, cfg, opts, tmp, assign):
        return (
            {r["Accession"]: Counter({"A" * 80: 6, "C" * 80: 4}) for r in libs},
            {r["Accession"]: {} for r in libs},
        )

    from probe_sequencing import extra_workflows

    monkeypatch.setattr(extra_workflows, "versions", lambda opts: {})
    monkeypatch.setattr(workflows, "native", native)
    monkeypatch.setattr(
        cleanup,
        "r_filter",
        lambda counts, *a: {s: Counter({"A" * 80: 10}) for s in counts},
    )
    dest = tmp_path / "report"
    sensitivity.sensitivity(
        dest,
        folder,
        workflows=True,
        only=["Deblur"],
        amplicon_length=253,
        keep_stages=True,
        no_workflow_splits=True,
    )
    assert (dest / "stages").is_dir()
    plan = next(tables.rows(dest / "workflow_plan.tsv"))
    assert int(plan["lulu"]) == 1 and float(plan["max_cramers_v"]) == 0
    assert {
        float(r["count_mean"]) for r in tables.rows(dest / "cell_variability.tsv")
    } == {4, 6}
    assert all(
        float(r["change_pct"]) == 40 for r in tables.rows(dest / "lulu_comparison.tsv")
    )
    assert "LULU compares" in (dest / "report.json").read_text()
