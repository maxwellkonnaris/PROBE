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


def well_inputs(src):
    src.mkdir()
    dataset = "Synthetic wells"
    design, counts = [], []
    seq = "ACGT" * 25
    features = [seq, seq[:50] + "A" + seq[51:], "G" * 100, "T" * 100]
    for workflow, key, options in [
        ("DADA2", "pool", ["independent", "pseudo", "pooled"]),
        ("OTU", "identity", ["0.97", "0.99"]),
    ]:
        for i, option in enumerate(options):
            for role in ["choice", "half1", "half2"]:
                run = f"{workflow}-{i}-{role}"
                design.append(
                    dict(
                        dataset=dataset,
                        run=run,
                        role=role,
                        workflow=workflow,
                        configuration=json.dumps({key: [workflow, option]}),
                        reason="Illustrative counts",
                    )
                )
                for sample in range(4):
                    a = [75, 70, 25, 15][sample] - 4 * i - 10 * (workflow == "OTU")
                    b = 5 * (i + 1) if workflow == "DADA2" else 0
                    for f, n in zip(features, [a, b, 95 - a - b, 5]):
                        value = {"choice": n, "half1": n // 2, "half2": n - n // 2}[
                            role
                        ]
                        if value:
                            counts.append(
                                dict(run=run, sample=sample, feature=f, count=value)
                            )
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    tables.write_rows(
        src / "blocks.tsv",
        [dict(dataset=dataset, sample=s, block=s // 2) for s in range(4)],
    )


def test_unit_name_only_changes_wording(tmp_path):
    src = tmp_path / "inputs"
    well_inputs(src)
    original, named = tmp_path / "default", tmp_path / "named"
    sensitivity.sensitivity(original, src)
    assert (
        cli.main(
            [
                "sensitivity",
                "--inputs",
                str(src),
                "--block-name",
                "well",
                "-o",
                str(named),
            ]
        )
        == 0
    )
    assert (
        json.loads((named / "report.json").read_text())["settings"]["block_name"]
        == "well"
    )

    def outputs(folder):
        return {p.name: p.read_bytes() for p in folder.glob("*.tsv")}

    assert outputs(original) == outputs(named)
    with pytest.raises(ValueError, match="--block-name"):
        sensitivity.sensitivity(tmp_path / "invalid", src, block_name=" ")


def instrument_report(folder):
    """Install error listeners before the report starts, then exercise every menu."""
    capture = """
    <script id="capture">
    const faults=[];
    function fault(msg){faults.push(String(msg));document.body.dataset.errors=faults.join(" | ")}
    addEventListener("error",e=>fault(e.message||e.target.src),true);
    addEventListener("unhandledrejection",e=>fault(e.reason));
    </script>"""
    check = r"""
    <script id="exercise">
    function requirePanel(ok,name){if(!ok)throw Error("Missing "+name)}
    function changeMenu(id,value){
      $(id).value=value;
      $(id).dispatchEvent(new Event("change"));
      if(faults.length)throw Error(faults[0]);
    }
    function options(id){
      const values=Array.from($(id).options,o=>o.value).filter(Boolean);
      requirePanel(values.length,id+" choices");
      return values;
    }
    $("details").open=true;
    for(const d of options("dataset")){
      changeMenu("dataset",d);
      for(const m of options("metric"))for(const w of options("workflow")){
        changeMenu("metric",m);changeMenu("workflow",w);
        requirePanel($("overview").querySelector("tbody tr"),"shares");
        requirePanel($("panels").textContent.includes("Which runs completed?"),"run list");
        requirePanel($("panels").textContent.includes("Distribution of variation"),"variation");
        requirePanel($("results").querySelector("svg circle"),"effect figure");
        if(report.summary.studies[d].samples>1){
          for(const title of ["How different are the results?","What happens if I change only one setting?","Which reads depend on the pipeline?"])requirePanel($("figure").textContent.includes(title),title);
        }
        const main=document.querySelector("main").cloneNode(true);
        main.querySelectorAll("#legendPanel,#details,script").forEach(n=>n.remove());
        requirePanel(!/mean difference|between blocks|exact sequences/i.test(main.textContent),"plain-language results");
        requirePanel(!/\bblocks?\b/i.test(document.querySelector("main").textContent),"sampling unit labels");
        const figure=$("figure").textContent;
        requirePanel(figure.includes("Every different sequence counted separately"),"sequence heading");
        if(p.merged_figure?.[d])requirePanel(figure.includes("Near-identical sequences counted as one (97%)"),"merged heading");
        requirePanel(figure.includes("Each row is a separate comparison. They don't add up to 100."),"setting note");
        if(report.summary.studies[d].blocked){
          const name=report.settings.block_name||"sampling unit";
          for(const phrase of ["Two different "+name+"s","Two samples from the same "+name,"DADA2 pooling: independent, pseudo or pooled"]){
            requirePanel(figure.includes(phrase),phrase);
          }
          requirePanel($("resultLead").textContent.startsWith("Switching workflow changes about "),"workflow sentence");
          requirePanel($("resultLead").textContent.includes(" of every 100 reads in a sample. Two different "+name+"s differ by about "),"sample sentence");
          requirePanel($("paragraph").textContent.includes($("resultLead").textContent),"copied wording");
        }
        const ticks=[...$("figure").querySelectorAll(".axisTick")];
        requirePanel(ticks.length>=3&&ticks.every(n=>n.getAttribute("text-anchor")==="middle"),"centered axis ticks");
        requirePanel(!$("legendPanel").open&&!$("textPanel").open,"compact results");
        if(report.settings.case)requirePanel(!$("findingsPanel").hidden&&$("conclusion").textContent,"findings");
      }
      for(const f of options("feature")){
        changeMenu("feature",f);
        requirePanel($("profile").querySelector("table"),"sequence profile");
      }
    }
    render(true);changeMenu("feature",options("feature")[0]);
    document.body.dataset.menus="passed";
    </script>"""
    html = (folder / "report.html").read_text(encoding="utf8")
    path = folder / "instrumented.html"
    path.write_text(
        html.replace("<script>", capture + "<script>", 1).replace(
            "</html>", check + "</html>"
        ),
        encoding="utf8",
    )
    return path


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
    wells = tmp_path / "wells"
    well_inputs(wells)
    default, named = tmp_path / "default", tmp_path / "named"
    sensitivity.sensitivity(default, wells)
    sensitivity.sensitivity(named, wells, block_name="well")
    ungrouped = make(tmp_path, "ungrouped")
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
        (default, ["Two different sampling units", "2 independent sampling units"]),
        (named, ["Two different wells", "2 independent wells"]),
        (ungrouped, ["No groups supplied", "Findings were not tested"]),
        (a, ["With one sample", "Unavailable"]),
        (b, ["Findings were not tested", "--case NAME"]),
        (c, ["ALDEx3 tested a versus b in 4 of 4", "Effect on findings"]),
        (dest, ["Cut length was the top DADA2", "3 of 3 datasets", "Setting ranges"]),
    ]:
        path = folder / "report.html" if folder == dest else instrument_report(folder)
        dom = (
            subprocess.run(
                [
                    chrome,
                    "--headless",
                    "--disable-gpu",
                    "--disable-background-networking",
                    f"--user-data-dir={tmp_path / 'profile'}",
                    "--dump-dom",
                    "--virtual-time-budget=500",
                    path.as_uri()
                    + ("#dataset=Synthetic&taxon=Maple" if folder == demo else ""),
                ],
                capture_output=True,
                check=True,
                timeout=45,
            )
            .stdout.decode()
            .split("<script>")[0]
        )
        if folder != dest:
            body = dom.split("<body", 1)[1].split(">", 1)[0]
            assert "data-errors=" not in body and 'data-menus="passed"' in body, (
                folder.name,
                body[:300],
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
