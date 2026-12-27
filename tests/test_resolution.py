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
    merged_cells = list(tables.rows(dest / "merged_cell_variability.tsv"))
    assert len(merged_cells) == 2
    for row in merged_cells:
        assert float(row["count_mean"]) == 15 and float(row["relative_mean"]) == 1
        assert float(row["relative_sd"]) == float(row["count_variance"]) == 0
        assert row["count_workflow_pct"] == row["relative_settings_pct"] == ""
    assert (dest / "merged_sample_depth.tsv").read_bytes() == (
        dest / "sample_depth.tsv"
    ).read_bytes()
    merged_points = list(tables.rows(dest / "merged_effect_points.tsv"))
    assert all(float(r["difference_pct"]) == 0 for r in merged_points)
    assert any(
        float(r["difference_pct"]) > 0 for r in tables.rows(dest / "effect_points.tsv")
    )
    page = (dest / "report.html").read_text(encoding="utf8")
    payload = json.loads(
        page.split("const report=", 1)[1].split(", p=report.plot", 1)[0]
    )["plot"]
    assert payload["figure"]["test"]["categories"][2]["pct"] == pytest.approx(100)
    assert payload["merged_figure"]["test"]["categories"][2]["pct"] == 0
    assert {r["representative"] for r in payload["cluster_map"]} == {c}
    assert {r["reads"] for r in payload["cluster_profiles"]} == {30}
    assert resolution.cluster({b: b, c: c, other: other}, {b: 10, c: 100}, 1) == {
        b: c,
        c: c,
        other: other,
    }


def test_report_outcome_and_example(tmp_path):
    import subprocess

    from probe_sequencing import example

    chrome = shutil.which("google-chrome") or shutil.which("chromium")
    if not chrome:
        pytest.skip("needs Chrome")
    folder = tmp_path / "demo"
    example.demo(folder)
    page = tmp_path / "check.html"
    page.write_text(
        (folder / "report.html").read_text(encoding="utf8")
        + """
    <script>
    const fixed=$("sources").textContent;
    const tests=[];
    for(const k of ["composition","counts","detection","richness","zeros"]){
      $("metric").value=k;
      $("metric").dispatchEvent(new Event("change"));
      tests.push($("lead").textContent.toLowerCase().includes(outcomes[k].toLowerCase()));
      tests.push($("sources").textContent===fixed);
      if(k==="composition")tests.push(!!document.querySelector("#overview .luck"));
      if(k==="zeros")tests.push($("luckNote").textContent.includes("probably too high"));
    }
    $("example").click();
    tests.push($("results").querySelectorAll("svg circle").length>0);
    tests.push($("details").contains($("overview")) && $("findingsPanel").hidden);
    tests.push($("designNote").textContent.includes("Findings were not tested"));
    tests.push($("legend").textContent.includes("Each point is one sequence."));
    tests.push($("groupsTable").querySelectorAll("tbody tr").length===5);
    tests.push($("profile").textContent.includes("Mean relative abundance by workflow"));
    document.body.textContent=tests.every(Boolean)?"checks passed":JSON.stringify(tests);
    </script>""",
        encoding="utf8",
    )
    dom = subprocess.check_output(
        [
            chrome,
            "--headless",
            "--disable-gpu",
            "--disable-background-networking",
            f"--user-data-dir={tmp_path / 'profile'}",
            "--dump-dom",
            page.as_uri(),
        ],
        timeout=45,
    ).decode()
    assert ">checks passed</body>" in dom, dom[-400:]


def test_effect_size_and_disjoint_read_shares():
    from probe_sequencing import effects

    names = ["a", "b", "c", "d"]
    groups = {"A": [0, 1], "B": [2]}
    full = [{s: {"x": n, "y": 10 - n} for s in names} for n in (2, 6, 10)]
    rows = list(
        effects.points(
            "D",
            names,
            groups,
            full,
            ["west", "west", "east", "east"],
            {},
            {("A", "pool"): [(0, 1)]},
            [full, full[::-1]],
            set(),
            True,
        )
    )
    assert sum(r["comparison"] == "blocks" for r in rows) == 4
    assert sum(r["comparison"] == "same" for r in rows) == 2

    def feature(f, mean, detected, shift):
        return dict(
            dataset="D",
            feature=f,
            outcome="composition",
            mean=mean,
            main_runs=3,
            detected_runs=detected,
            sample_variance=1,
            shared_shift=shift,
            uneven_shift=0,
        )

    data = effects.summary(
        rows,
        [feature("x", 0.5, 3, 0), feature("y", 0.3, 2, 0), feature("z", 0.2, 3, 1)],
        [],
    )["D"]
    points = {r["key"]: r for r in data["points"]}
    assert points["workflows"]["mean"] == pytest.approx(60)
    assert points["settings"]["mean"] == pytest.approx(40)
    assert points["reads"]["mean"] == pytest.approx(60 / 2**0.5)
    assert points["pool"]["values"] == [40] * 4
    assert [r["pct"] for r in data["categories"]] == pytest.approx([50, 30, 20])


def test_between_workflows_compares_pipelines_before_averaging():
    from probe_sequencing import effects

    # A and B have identical mean profiles. Their pipelines differ by 50%.
    # A:C also averages 50%, B:C averages 0%. Pair counts are 2, 6 and 3.
    groups = {"A": [0, 1], "B": [2], "C": [3, 4, 5]}
    full = [{"s": {"x": n, "y": 10 - n}} for n in (0, 10, 5, 5, 5, 5)]
    points = list(
        effects.points("D", ["s"], groups, full, ["s"], {}, {}, [], set(), False)
    )
    assert next(
        r["difference_pct"] for r in points if r["comparison"] == "workflows"
    ) == pytest.approx(100 / 3)


@pytest.mark.skipif(not shutil.which("vsearch"), reason="needs VSEARCH")
def test_singletons_cannot_steal_a_common_sequence(tmp_path):
    import random

    a = "".join(random.Random(42).choices("ACGT", k=500))

    def mutate(seq, start, stop):
        bases = list(seq)
        for i in range(start, stop, 20):
            bases[i] = "C" if bases[i] != "C" else "A"
        return "".join(bases)

    b = mutate(a, 20, 240)
    c = mutate(b, 250, 450)
    for copies in (0, 1, 4):
        seqs = {"A": a, "B": b}
        totals = {"A": 12000, "B": 6000}
        if copies:
            seqs["C"] = c
            totals["C"] = copies
        mapping = resolution.cluster(seqs, totals, 1, peak={**totals, "C": 1})
        assert mapping["A"] == mapping["B"] == "A"
        if copies:
            assert mapping["C"] == "C"
    assert resolution.cluster({"C": c}, {"C": 1}, 1) == {"C": "C"}

    from probe_sequencing import swaps

    src = tmp_path / "inputs"
    src.mkdir()
    design, counts = [], []
    for i in range(5):
        w = "mothur" if i else "DADA2"
        run = f"p{i}"
        design.append(
            dict(
                dataset="example",
                run=run,
                role="choice",
                workflow=w,
                reason="fixture",
                configuration=json.dumps({"option": [w, i]}),
            )
        )
        for feature, n in [(a, 12000), (b, 6000), (c, int(i > 0))]:
            if n:
                counts.append(dict(run=run, sample="lib", feature=feature, count=n))
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    out = tmp_path / "result"
    sensitivity.sensitivity(out, src)
    mapped = {r["feature"]: r for r in tables.rows(out / "merged_map.tsv")}
    assert float(mapped[c]["main_reads"]) == 4
    assert float(mapped[c]["max_pipeline_reads"]) == 1
    assert mapped[b]["representative"] == a
    assert swaps.merged_lookup(out, {f: f for f in mapped}, 1) == {a: a, b: a, c: c}
    assert "at least two reads" in (out / "report.html").read_text(encoding="utf8")
