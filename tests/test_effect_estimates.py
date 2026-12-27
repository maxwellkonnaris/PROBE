import csv
import json
import shutil
import statistics
import subprocess
from pathlib import Path

import pytest

from probe_sequencing import aldex, reports, sensitivity, tables

NUMERIC = (
    "mean_log2_effect mean_hc3_se mc_effect_sd lower_95 upper_95 p q "
    "effect var_samples var_counts var_scale draws gamma case_samples control_samples"
).split()


def inputs(folder, plans, grouped=True):
    folder.mkdir()
    design, counts = [], []
    for run, workflow, role, level, features in plans:
        design.append(
            dict(
                dataset="study",
                run=run,
                workflow=workflow,
                role=role,
                configuration=json.dumps({"cut": [workflow, level]}),
                reason="fixture",
            )
        )
        for f, values in features.items():
            for i, n in enumerate(values):
                counts.append(dict(run=run, sample=f"sample{i}", feature=f, count=n))
    tables.write_rows(folder / "design.tsv", design)
    tables.write_rows(folder / "counts.tsv", counts)
    if grouped:
        tables.write_rows(
            folder / "groups.tsv",
            [
                dict(dataset="study", sample=f"sample{i}", group=g)
                for i, g in enumerate("aaabbb")
            ],
        )


def test_finished_main_only_and_missing_statuses(tmp_path, monkeypatch):
    def fit(features, names, values, *args):
        if "unavailable" in features:
            raise ValueError("No estimable test")
        return (
            [
                dict(
                    feature=f,
                    mean_log2_effect=0,
                    effect=0,
                    var_samples=0.25,
                    var_counts=0.01,
                    var_scale=0.25,
                    mean_hc3_se=0.5,
                    mc_effect_sd=0.1,
                    lower_95=-1,
                    upper_95=1,
                    p=1,
                    p_adj_bh="" if f == "partial" else 1,
                )
                for f in features
            ],
            {},
            [],
        )

    monkeypatch.setattr(aldex, "compare", fit)
    monkeypatch.setattr(aldex, "runtime", lambda: "test")
    src = tmp_path / "inputs"
    base = {"x": [10] * 6, "y": [7] * 6}
    plans = [
        ("first", "A", "choice", 1, {**base, "partial": [1] * 6, "Lost": [2] * 6}),
        ("second", "A", "choice", 2, {**base, "unavailable": [2] * 6}),
        ("failed", "A", "choice", 3, {}),
        ("extra", "A", "matched", 4, {**base, "onlyExtra": [3] * 6}),
        ("control", "A", "half1", 1, {**base, "onlyHalf": [3] * 6}),
        ("stress", "A", "stress", 5, {**base, "onlyStress": [3] * 6}),
    ]
    inputs(src, plans)
    out = tmp_path / "out"
    sensitivity.sensitivity(out, src, case="a", control="b")
    rows = list(tables.rows(out / "effect_estimates.tsv"))
    assert len(rows) == 8
    assert {r["run"] for r in rows} == {"first", "second"}
    assert {r["feature"] for r in rows} == {"x", "y", "partial", "unavailable"}
    by_key = {(r["run"], r["feature"]): r for r in rows}
    assert by_key["first", "x"]["status"] == "estimated"
    assert by_key["first", "x"]["mean_log2_effect"] == "0"
    assert by_key["first", "partial"]["status"] == "can't be compared"
    assert by_key["second", "partial"]["status"] == "not detected"
    assert by_key["second", "x"]["status"] == "can't be compared"
    assert by_key["second", "x"]["reason"] == "No estimable test"
    assert by_key["first", "unavailable"]["status"] == "not detected"
    for r in rows:
        if r["status"] != "estimated":
            assert all(r[k] == "" for k in NUMERIC)
    assert not (out / "merged_effect_estimates.tsv").exists()
    assert reports.verify(out)["verified"] > 0


def test_no_contrast_no_estimates(tmp_path):
    src = tmp_path / "inputs"
    inputs(src, [("one", "A", "choice", 1, {"x": [10] * 6, "y": [7] * 6})], False)
    out = tmp_path / "out"
    sensitivity.sensitivity(out, src)
    assert not list(out.glob("*effect_estimates.tsv"))


def test_live_draws_and_merged_refit(tmp_path, monkeypatch):
    if not shutil.which("vsearch"):
        pytest.skip("needs VSEARCH")
    try:
        aldex.runtime()
    except ImportError:
        pytest.skip("needs ALDEx3")
    src = tmp_path / "inputs"
    a = "ACGT" * 25
    b = a[:50] + "A" + a[51:]
    c = "TGCA" * 25
    d = "GATC" * 25
    base = {
        a: [50, 30, 70, 30, 45, 80],
        c: [10, 6, 4, 8, 7, 5],
        d: [25, 36, 15, 17, 26, 49],
    }
    extra = [9, 5, 7, 4, 8, 6]
    joined = [n + m for n, m in zip(base[a], extra)]
    inputs(
        src,
        [
            ("one", "DADA2", "choice", 1, {**base, b: extra}),
            ("two", "OTU", "choice", 2, {**base, a: joined}),
        ],
    )

    # Capture the original arrays from the same fits to check the R summaries independently.
    raw = []
    original = aldex.call
    bridge = Path(aldex.__file__).with_name("aldex_bridge.R")

    def capture(args, folder=None):
        if folder is None:
            return original(args)
        code = """
        sys.source(commandArgs(TRUE)[5], envir=globalenv())
        draws <- data.frame(beta=as.vector(fit$estimate[i,,]), se=as.vector(fit$std.error[i,,]),
                            p=fit$p.val[i,], q=fit$p.val.adj[i,],
                            shift=rep(Lambda[i,], each=nrow(beta)))
        stopifnot(max(abs(rowMeans(pt((res$lower_95-beta)/se,df))-.025)) < 1e-8,
                  max(abs(rowMeans(pt((res$upper_95-beta)/se,df))-.975)) < 1e-8)
        write.csv(draws,"draws.csv",row.names=FALSE)
        """
        proc = subprocess.run(
            ["Rscript", "--vanilla", "-e", code, *args, str(bridge.resolve())],
            cwd=folder,
            capture_output=True,
            text=True,
            check=True,
        )
        with (folder / "draws.csv").open() as stream:
            raw.append(list(csv.DictReader(stream)))
        return proc

    monkeypatch.setattr(aldex, "call", capture)
    out = tmp_path / "out"
    sensitivity.sensitivity(out, src, case="a", control="b", da_draws=16)
    assert len(raw) == 3  # Both pipelines have the same merged table.
    for prefix, dimensions in (("", (4, 3)), ("merged_", (3, 3))):
        rows = list(tables.rows(out / (prefix + "effect_estimates.tsv")))
        assert len(rows) == 2 * dimensions[0]
        assert {r["feature"] for r in rows} == ({a, c, d} if prefix else {a, b, c, d})
        for index, run in enumerate(("one", "two")):
            found = [r for r in rows if r["run"] == run and r["status"] == "estimated"]
            assert len(found) == dimensions[index]
            for j, r in enumerate(found):
                assert (r["case"], r["control"]) == ("a", "b")
                workflow = ("DADA2", "OTU")[index]
                assert r["workflow"] == workflow
                assert json.loads(r["settings"]) == {"cut": [workflow, index + 1]}
                draws = raw[2 if prefix else index][j :: len(found)]
                beta = [float(x["beta"]) for x in draws]
                se = [float(x["se"]) for x in draws]
                assert len(beta) == 16
                mu = statistics.mean(beta)
                sd = statistics.stdev(beta)
                adjusted = [float(x["beta"]) - float(x["shift"]) for x in draws]
                assert [
                    float(r[k]) for k in NUMERIC if k not in ("lower_95", "upper_95")
                ] == pytest.approx(
                    [
                        mu,
                        statistics.mean(se),
                        sd,
                        float(draws[0]["p"]),
                        float(draws[0]["q"]),
                        statistics.mean(adjusted),
                        statistics.mean(s * s for s in se),
                        statistics.variance(adjusted),
                        0.25,
                        16,
                        0.5,
                        3,
                        3,
                    ]
                )
        summary = list(tables.rows(out / (prefix + "effect_uncertainty.tsv")))
        assert len(summary) == dimensions[0]
        assert all(int(r["pipelines_finished"]) == 2 for r in summary)
        assert all(
            r["range_status"] == ("incomplete" if r["feature"] == b else "complete")
            for r in summary
        )
        assert (
            len(list(tables.rows(out / (prefix + "abundance_uncertainty.tsv"))))
            == 6 * dimensions[0]
        )
    missing = next(
        r
        for r in tables.rows(out / "effect_estimates.tsv")
        if r["feature"] == b and r["run"] == "two"
    )
    assert missing["status"] == "not detected" and all(
        missing[k] == "" for k in NUMERIC
    )
    assert reports.verify(out)["verified"] > 0
