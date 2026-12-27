import json
from itertools import product

import pytest

from probe_sequencing import cli, reports, sensitivity, summary, tables


def make(
    root,
    name,
    cut=200,
    extra=False,
    fail=False,
    n=6,
    grouped=False,
    contrast=False,
    extras=0,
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
                **{f"seq-{j}": 2 + j for j in range(extras)},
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
                    t = 5 if sample < 2 else 0
                    for f, n in zip(features, [a, b, 100 - a - b - t, t]):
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


def test_depth_summary_without_compatible_sequences(tmp_path):
    src = tmp_path / "short"
    src.mkdir()
    tables.write_rows(
        src / "design.tsv",
        [
            dict(
                dataset="d",
                run=i,
                workflow="A",
                role="choice",
                reason="Example",
                configuration=json.dumps({"cut": ["A", n]}),
            )
            for i, n in enumerate([35, 40])
        ],
    )
    tables.write_rows(
        src / "counts.tsv",
        [
            dict(run=i, sample="S", feature="A" * n, count=10 + 4 * i)
            for i, n in enumerate([35, 40])
        ],
    )
    dest = tmp_path / "depth"
    sensitivity.sensitivity(dest, src)
    (sample,) = tables.rows(dest / "sample_depth.tsv")
    assert float(sample["depth_mean"]) == 12 and float(sample["depth_sd"]) == 2
    assert not (dest / "cell_variability.tsv").exists()


def test_sample_names_are_optional_and_unique(tmp_path):
    assert sensitivity.sample_labels(tmp_path) == {}
    path = tmp_path / "names.csv"
    path.write_text("sample,label\nS01,North\n")
    assert sensitivity.sample_labels(tmp_path) == {"S01": "North"}
    with path.open("a") as f:
        f.write("S01,South\n")
    with pytest.raises(ValueError, match="Duplicate sample"):
        sensitivity.sample_labels(tmp_path)


def check_matrix_exports(folder):
    html = (folder / "report.html").read_text(encoding="utf8")
    plot = json.loads(html.split("const report=", 1)[1].split(", p=report.plot", 1)[0])[
        "plot"
    ]
    for prefix in ("", "merged_"):
        source = folder / (prefix + "cell_variability.tsv")
        if not source.exists():
            continue
        cells = list(tables.rows(source))
        data = plot[prefix + "sequences"][cells[0]["dataset"]]
        saved = {
            (sample, r[0]): r for sample, rows in data["samples"].items() for r in rows
        }
        for field in ("relative_mean", "relative_sd", "count_mean", "count_sd"):
            matrix = {
                r["feature"]: r for r in tables.rows(folder / (prefix + field + ".tsv"))
            }
            for cell in cells:
                assert matrix[cell["feature"]][cell["sample"]] == cell[field]
        for cell in cells:
            row = saved.get((cell["sample"], cell["feature"]))
            if not int(cell["detected"]):
                assert row is None
                continue
            for index, metric in enumerate(("count", "relative"), 1):
                assert row[index][:3] == [
                    float(format(float(cell[metric + "_" + key]), ".4g"))
                    for key in ("mean", "sd", "sd_over_mean")
                ]
                means = json.loads(cell[metric + "_workflow_means"])
                assert row[index][-1] == [
                    float(format(means[w], ".4g")) for w in data["workflows"]
                ]


def test_full_matrices_and_sparse_report(tmp_path):
    well_inputs(tmp_path / "reads")
    out = tmp_path / "report"
    sensitivity.sensitivity(out, tmp_path / "reads")
    check_matrix_exports(out)
    assert any(r["detected"] == "0" for r in tables.rows(out / "cell_variability.tsv"))
    assert reports.verify(out)


def test_nondetection_distinguishes_workflow_level_and_interactions():
    from probe_sequencing.joint import missing_cause

    configs = [
        {"minsize": ("UNOISE", n), "alpha": ("UNOISE", a)}
        for n, a in product(("4", "8"), ("1", "2"))
    ] + [{}]
    groups = {"UNOISE": [0, 1, 2, 3], "DADA2": [4]}
    assert (
        missing_cause({2, 3}, groups, configs)
        == "not detected with UNOISE minimum abundance 8"
    )
    assert missing_cause({4}, groups, configs) == "not detected by DADA2"
    assert missing_cause({0, 3}, groups, configs) == "several settings"
    assert missing_cause({2}, groups, configs) == "several settings"


def test_within_sample_workflow_weights_and_mock_exclusion(tmp_path):
    src, dest = tmp_path / "inputs", tmp_path / "result"
    src.mkdir()
    design, counts = [], []
    for run, workflow, high in [("one", "A", 90), ("two", "A", 10), ("three", "B", 0)]:
        design.append(
            dict(
                dataset="pool",
                run=run,
                workflow=workflow,
                role="choice",
                configuration=json.dumps({"pool": [workflow, run]}),
                reason="Test",
            )
        )
        for sample, a, total in [
            ("deep", high, 100),
            ("small", 0, 10),
            ("Mock_S280_L001", 10000, 10000),
            ("standard", 1000, 1000),
        ]:
            for feature, value in [("a", a), ("b", total - a), ("Lost", 50)]:
                if value:
                    counts.append(
                        dict(run=run, sample=sample, feature=feature, count=value)
                    )
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    (src / "mocks.tsv").write_text("sample\treference\nstandard\tstandard.fa\n")
    (src / "standard.fa").write_text(">mock\n" + "A" * 40 + "\n")
    sensitivity.sensitivity(dest, src)
    html = (dest / "report.html").read_text(encoding="utf8")
    data = json.loads(html.split("const report=", 1)[1].split(", p=report.plot", 1)[0])[
        "plot"
    ]["sequences"]["pool"]
    assert set(data["samples"]) == {"deep", "small"}
    assert data["excluded"] == ["Mock_S280_L001", "standard"]
    assert {r["sample"] for r in tables.rows(dest / "cell_variability.tsv")} == {
        "deep",
        "small",
        *data["excluded"],
    }
    average = data["average"]
    a, b = sorted(average["rows"])
    assert a[0] == "a" and b[0] == "b"
    variance = (65**2 + 15**2 + 2 * 25**2) / 4 / 100**2 / 2
    assert a[1:3] == pytest.approx([0.125, variance**0.5], rel=0.001)
    assert a[3] == pytest.approx([0.25, 0])
    assert a[4][0] ** 2 == pytest.approx(0.25 * 0.75 / 100 / 2, rel=0.001)
    assert a[4][1] ** 2 == pytest.approx(0.25**2 / 2, rel=0.001)
    assert a[4][2] ** 2 == pytest.approx(0.4**2 / 2, rel=0.001)
    assert a[5] == pytest.approx(0.125)
    assert a[1] + b[1] == pytest.approx(1)
    assert data["settings"] == [["A", "pool", ["one", "two"]]]
    assert average["changes"] == pytest.approx([40])
    assert data["comparisons"]["deep"]["changes"] == pytest.approx([80])
    assert data["comparisons"]["small"]["changes"] == [0]
    assert average["causes"] == {"a": "not detected by B", "b": 0}


def test_opposite_shifts_do_not_cancel(tmp_path):
    src, dest = tmp_path / "inputs", tmp_path / "result"
    src.mkdir()
    design, counts = [], []
    for i in range(2):
        design.append(
            dict(
                dataset="shifts",
                run=str(i),
                workflow="UNOISE",
                role="choice",
                reason="Test",
                configuration=json.dumps({"minsize": ["UNOISE", 4 + 4 * i]}),
            )
        )
        for j, sample in enumerate(("first", "second")):
            for f, n in [("x", 90 if i == j else 10), ("y", 10 if i == j else 90)]:
                counts.append(dict(run=i, sample=sample, feature=f, count=n))
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    sensitivity.sensitivity(dest, src)
    html = (dest / "report.html").read_text(encoding="utf8")
    data = json.loads(html.split("const report=", 1)[1].split(", p=report.plot", 1)[0])[
        "plot"
    ]["sequences"]["shifts"]
    assert data["average"]["changes"] == pytest.approx([80])
    for _, mean, sd, _, sources, sample_sd in data["average"]["rows"]:
        assert (mean, sd, sample_sd) == pytest.approx((0.5, 0.4, 0))
        assert sources[:3] == pytest.approx([0.05, 0, 0.4])


def test_rank_ties_and_ordination():
    import numpy as np

    from probe_sequencing import effects

    matrix = effects.rank_agreement(
        [[1, 2, 2, 4, 5], [5, 4, 4, 2, 1], [2] * 5, [1, 2, 3, 4, 5]]
    )
    assert matrix[0][1] == pytest.approx(-1)
    assert matrix[0][3] == pytest.approx((9.5 / 10) ** 0.5)
    assert matrix[2] == [None] * 4
    d = np.array([[0.0, 0.25, 1.0], [0.25, 0.0, 0.75], [1.0, 0.75, 0.0]])
    ordination = effects.ordination(d, np.arange(3))
    assert ordination["axes"] == 1
    x = np.array(ordination["xy"])[:, 0]
    np.testing.assert_allclose(abs(x[:, None] - x), d, atol=1e-12)
    assert effects.ordination(np.zeros((3, 3)), np.arange(3))["axes"] == 0


def test_read_retention_uses_individual_step_inputs():
    from probe_sequencing import effects

    runs = [dict(run="r", workflow="OTU")]
    sections = {
        "step_reads": [
            dict(run="r", sample="study", step="merged", reads_in=100, lost=20),
            dict(run="r", sample="study", step="assigned", reads_in=80, lost=20),
            dict(run="r", sample="Mock", step="assigned", reads_in=100, lost=0),
        ],
        "sample_metrics": [
            dict(
                run="r", sample="study", stage="final", depth=60, lost=40, unassigned=""
            )
        ],
    }
    assert effects.retention(runs, ["study"], sections) == [
        ["OTU", [["merged", 20], ["assigned", 25]], 60]
    ]
    assert effects.retention(runs, [], sections) == [["OTU", [], None]]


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
      const ids=Object.keys(p.sample_depths[d]);
      const names=ids.map(id=>p.sample_labels[id]?p.sample_labels[id]+" ("+id+")":id);
      const rows=[...$("sampleRows").querySelectorAll("tbody tr")];
      requirePanel(rows.length===ids.length&&rows.every((r,i)=>r.cells[0].textContent===names[i]),"all sample names");
      if(!report.summary.studies[d].blocked)requirePanel(!/\b(wells?|sites?|blocks?|sampling units?)\b/i.test(document.querySelector("main").textContent),"ungrouped wording");
      requirePanel(!$("studyStats").hidden&&$("studyStats").textContent.includes("Sampling depth"),"study summary");
      requirePanel(amount(.0001,2)==="<0.1%"&&amount(.0005,2)==="0.1%","nonzero rounding");
      requirePanel($("population").options[0].text==="Average over samples","sample means");
      requirePanel($("workflowPlots").children.length>=1,"per-workflow panels");
      const groupCounts=()=>[...$("groupsTable").querySelectorAll("tbody tr")].map(tr=>Number(tr.cells[2].textContent));
      for(const view of options("resolution")){
        changeMenu("resolution",view);
        const data=(view==="1"?p.merged_sequences:p.sequences)[d];
        requirePanel($("groupsTable").textContent.includes("Smaller than read-sampling error"),"sampling group");
        requirePanel(getComputedStyle($("settingRows")).maxHeight==="none","settings height");
        requirePanel([...$("workflowPlots").querySelectorAll("[data-sequence]")].every(n=>["#d66319","#b8b8b8"].includes(n.getAttribute("fill"))),"workflow symbols");
        const axes=data.diversity.ordination.axes;
        for(const axis of ["x","y"].slice(0,axes)){
          const ticks=[...$("ordination").querySelectorAll('[data-axis="'+axis+'"]')];
          requirePanel(new Set(ticks.map(t=>t.textContent)).size>=3,"PCoA tick labels "+axis);
        }
        const bins=[0,0,0,0,0];
        for(const [,mean,sd,,sources] of data.average.rows)bins[mean<.001?4:sd/mean<=.1?0:sd/mean<=.25?1:sd<=sources[0]?2:3]++;
        requirePanel(String(groupCounts())===String(bins),"group membership");
        requirePanel($("figure").querySelectorAll("[data-sequence]").length===data.average.rows.filter(r=>r[2]>0).length,"log zeros");
        requirePanel($("dependentTable").querySelectorAll("tbody tr").length===Math.min(20,bins[3]),"first dependent sequences");
        if(bins[3]>20){
          $("showDependent").click();
          requirePanel($("dependentTable").querySelectorAll("tbody tr").length===bins[3],"full table");
          $("showDependent").click();
          requirePanel($("dependentTable").querySelectorAll("tbody tr").length===20,"collapsed table");
        }
        requirePanel($("matrixView").value===view,"synchronized view");
        const svg=$("figure").querySelector("svg");
        requirePanel(svg&&svg.firstElementChild.getAttribute("fill")==="white","print background");
        requirePanel([...svg.querySelectorAll("[data-sequence]")].every(n=>n.querySelector("title").textContent.includes(n.dataset.sequence)),"point identity");
        requirePanel([...svg.querySelectorAll('[data-sequence][fill="#b8b8b8"]')].every(n=>n.getAttribute("stroke")==="none"),"no low abundance outlines");
        requirePanel($("settingRows").querySelectorAll("tbody tr").length===data.settings.length,"matched settings");
        changeMenu("population",ids.at(-1));
        requirePanel($("legend").textContent.includes(names.at(-1)),"sample caption");
        requirePanel(groupCounts().reduce((a,b)=>a+b)===data.samples[ids.at(-1)].length,"single sample");
        changeMenu("population","");
        for(const [key,value] of [["meanCut",100],["lowCut",30],["highCut",40],["lowCut",10],["highCut",25],["meanCut",0.1]]){
          $(key).value=value;$(key).dispatchEvent(new Event("input"));
          if(value===100)requirePanel(groupCounts()[4]===data.average.rows.length,"mean cutoff");
          if(value===30)requirePanel(!$("cutWarning").hidden&&$("results").hidden,"invalid cutoffs");
        }
        requirePanel(String(groupCounts())===String(bins),"restored cutoffs");
      }
      if(d==="single"){
        const saved=p.sequences[d].average;
        const rows=Array.from({length:28},(_,i)=>["feature"+i,1/28,0.03,[1/28],[.005,0,.03,.005],0]);
        rows[0][4][1]=Math.sqrt(.98)*.03;
        p.sequences[d].average={...saved,rows,causes:{feature0:"not detected by A"}};
        changeMenu("population","");
        requirePanel(!$("showDependent").hidden&&$("dependentTable").querySelectorAll("tbody tr").length===20,"twenty rows");
        const first=$("dependentTable").querySelector("tbody tr");
        requirePanel(first.cells[0].textContent.includes("*")&&first.textContent.includes("98.0%")&&first.lastChild.textContent.startsWith("mostly workflow"),"workflow variance");
        $("showDependent").click();
        requirePanel($("dependentTable").querySelectorAll("tbody tr").length===28,"expand all");
        $("showDependent").click();
        requirePanel($("dependentTable").querySelectorAll("tbody tr").length===20,"collapse rows");
        p.sequences[d].average=saved;changeMenu("population","");
      }
      if(ids.length>30){
        requirePanel(!$("pairSearch").hidden&&$("pairGrid").hidden,"pair search");
        requirePanel(!$("pairList").children.length,"closed pair table");
        $("pairSearch").open=true;$("pairSearch").ontoggle();
        requirePanel(!$("ratioRows").children.length,"closed ratio table");
        $("distanceRatios").open=true;$("distanceRatios").ontoggle();
        requirePanel($("ratioRows").querySelectorAll("tbody tr").length===50,"first pair page");
        $("ratioNext").click();
        requirePanel($("ratioCount").textContent.startsWith("51–100"),"second pair page");
        $("pairQuery").value=names.at(-1);$("pairQuery").dispatchEvent(new Event("input"));
        requirePanel($("pairList").querySelectorAll("tbody tr").length===ids.length-1,"pair matches");
        $("pairQuery").value="absent";$("pairQuery").dispatchEvent(new Event("input"));
        requirePanel($("pairCount").textContent==="No matching pairs","empty search");
      }else if(ids.length>1){
        requirePanel($("pairGrid").querySelectorAll("tbody th").length===ids.length,"matrix labels");
        const cells=$("pairGrid").querySelectorAll("tbody td");
        requirePanel(cells[1].textContent===cells[ids.length].textContent,"symmetric grid");
        if(d==="groups")requirePanel(cells[1].textContent==="N/A"&&rows[0].textContent.includes("closest compared sample"),"partial pairs");
      }
      requirePanel($("paragraph").children.length===4,"four results lines");
      requirePanel($("spreadPlot").querySelector("svg")&&$("spreadRows").querySelector("table"),"variance sources");
      requirePanel($("figure").querySelector("polyline[data-sampling]"),"sampling error");
      for(const m of options("diversityMeasure")){
        changeMenu("diversityMeasure",m);
        requirePanel($("diversityRows").querySelectorAll("tbody tr").length===ids.length,"diversity samples");
      }
      if(ids.length>=5)for(const m of options("rankMetric")){
        changeMenu("rankMetric",m);
        requirePanel($("rankGrid").querySelector("tbody td[title]"),"rank agreement");
      }
      for(const m of options("pointColor")){
        changeMenu("pointColor",m);
        requirePanel($("ordination").querySelectorAll("circle").length===p.sequences[d].diversity.runs.length*ids.length,"PCoA points");
      }
      requirePanel($("legend").textContent.includes("Both axes use log scales"),"caption");
      if(ids.length===1)requirePanel(!$("limitsText").textContent.includes("assumed the samples were independent"),"single sample");
      for(const v of options("sequenceView")){
        changeMenu("matrixView",v);
        const dataset=(v==="0"?p.sequences:p.merged_sequences)[d];
        const summary=new Map(ids.map(id=>[id,new Map(dataset.samples[id].map(r=>[r[0],r]))]));
        const features=new Set(Object.values(dataset.samples).flat().map(r=>r[0]));
        for(const limit of options("matrixLimit")){
          changeMenu("matrixLimit",limit);
          requirePanel($("matrixGrid").querySelectorAll("tbody tr").length===Math.min(+limit,features.size),"matrix limit");
        }
        for(const metric of options("matrixMetric"))for(const color of options("matrixColor")){
          changeMenu("matrixMetric",metric);changeMenu("matrixColor",color);
          const source=Object.values(dataset.samples).flat();
          const high=color==="2"?1:Math.max(...source.map(r=>r[metric][1]));
          const cells=$("matrixGrid").querySelectorAll("tbody tr");
          for(const tr of cells)for(const [j,id] of ids.entries()){
            const feature=tr.cells[0].title,entry=summary.get(id).get(feature)?.[metric],td=tr.cells[j+1];
            const val=x=>x.toLocaleString("en-US",{minimumFractionDigits:1,maximumFractionDigits:1});
            const text=entry?(metric==="2"?(entry[0]<.0005?"<0.1%":val(100*entry[0])+"%"):val(entry[0])):"0";
            const split=entry&&entry[5].includes(0);
            requirePanel(td.textContent===(ids.length>30?"":text)+(split?"*":""),"matrix number or split");
            const f=entry&&high?Math.min(1,entry[color]/high):0;
            const stops=[[247,251,255],[222,235,247],[198,219,239],[158,202,225],[107,174,214],[66,146,198],[33,113,181],[8,81,156],[8,48,107]];
            const k=Math.min(7,Math.floor(8*f));
            const rgb=stops[k].map((x,i)=>Math.round(x+(stops[k+1][i]-x)*(8*f-k)));
            requirePanel(td.style.color===(f>=0.715?"white":entry?"black":"rgb(53, 70, 84)"),"contrast");
            requirePanel(td.style.backgroundColor===(entry?"rgb("+rgb.join(", ")+")":"rgb(222, 222, 222)"),"matrix fill");
          }
          for(const order of options("matrixSort"))changeMenu("matrixSort",order);
        }
        const button=$("matrixGrid").querySelector("tbody tr:last-child td:last-child button");
        const feature=button.closest("tr").cells[0].title;
        button.dispatchEvent(new MouseEvent("mouseover",{bubbles:true}));
        const tip=$("matrixTip").textContent;
        requirePanel(!$("matrixTip").hidden&&tip.includes(names.at(-1))&&tip.includes(feature)&&tip.includes("SD / mean")&&dataset.workflows.every(w=>tip.includes(w)),"matrix tooltip");
        button.click();
        requirePanel($("sequenceSample").value===ids.at(-1)&&$("cellSelection").textContent===tip.replaceAll("\n"," · "),"matrix drilldown");
        const present=summary.get(ids.at(-1)).has(feature);
        requirePanel(present?$("sequenceRows").querySelector("tr.selected")?.cells[0].textContent===feature:tip.includes("No pipeline"),"selected sequence");
        const absent=$("matrixGrid").querySelector('td[style*="222, 222, 222"] button');
        if(absent){absent.click();requirePanel($("cellSelection").textContent.includes("No pipeline"),"zero explanation")}
        const query=$("matrixSearch");query.value=feature;query.dispatchEvent(new Event("input"));
        requirePanel($("matrixGrid").querySelector("tbody th").title===feature,"search matrix");
        query.value="";query.dispatchEvent(new Event("input"));
        const download=HTMLAnchorElement.prototype.click,serialize=XMLSerializer.prototype.serializeToString;
        let svg="";
        HTMLAnchorElement.prototype.click=function(){requirePanel(this.download==="probe-matrix.svg","SVG download")};
        XMLSerializer.prototype.serializeToString=function(node){return svg=serialize.call(this,node)};
        $("saveMatrix").click();
        HTMLAnchorElement.prototype.click=download;XMLSerializer.prototype.serializeToString=serialize;
        const doc=new DOMParser().parseFromString(svg,"image/svg+xml");
        requirePanel(!doc.querySelector("parsererror")&&names.every(n=>doc.documentElement.textContent.includes(n))&&doc.documentElement.textContent.includes(feature),"exported SVG");
      }
      requirePanel($("limitsText").textContent.includes("It is not a standard error."),"SD description");
      for(const v of options("sequenceView")){
        changeMenu("sequenceView",v);
        const data=(v==="0"?p.sequences:p.merged_sequences)[d];
        requirePanel($("sampleView").value===v,"shared resolution");
        for(const id of [ids[0],ids.at(-1)]){
          changeMenu("sequenceSample",id);
          for(const m of options("sequenceMetric")){
            changeMenu("sequenceMetric",m);
            const cells=data.samples[id];
            requirePanel($("sequencePlot").querySelectorAll(".workflowMean").length===Math.min(15,cells.length)*data.workflows.length,"workflow markers");
            for(const sort of options("sequenceSort")){
              changeMenu("sequenceSort",sort);
              const score=r=>sort==="mean"?r[2][0]:r[m][1];
              const first=$("sequenceRows").querySelector("tbody tr").cells;
              const entry=cells.find(r=>r[0]===first[0].textContent);
              requirePanel(score(entry)===Math.max(...cells.map(score)),"sequence sort");
              requirePanel(first[6].textContent.includes(" of "+data.workflows.length+" workflow"),"found by");
              requirePanel(first[1].textContent.includes("±")&&first[2].textContent.includes("%"),"mean and SD");
              requirePanel(first[4].textContent===(entry[m][3]===""?"—":percent(entry[m][3])),"selected shares");
            }
          }
        }
      }
      if(report.summary.studies[d].blocked){
        requirePanel(rows.every(r=>r.classList.contains("flagged")),"closest comparison highlight");
        requirePanel(rows[0].textContent.includes("differs by 5."),"closest sample sentence");
      }
      for(const m of options("metric"))for(const w of options("workflow")){
        changeMenu("metric",m);changeMenu("workflow",w);
        requirePanel($("overview").querySelector("tbody tr"),"shares");
        requirePanel($("panels").textContent.includes("Run status"),"run list");
        requirePanel($("panels").textContent.includes("Distribution of variation"),"variation");
        requirePanel($("results").querySelector("svg circle"),"effect figure");
        requirePanel(![...document.querySelectorAll("main h1,main h2,main h3,main summary")].some(n=>n.textContent.includes("?")),"descriptive headings");
        requirePanel($("figure").textContent.includes("SD, as % of the mean"),"SD label");
        requirePanel($("figure").textContent.includes("Mean estimated relative abundance"),"mean label");
        requirePanel($("legend").textContent.includes("Each point is one sequence."),"sequence caption");
        if(report.settings.case)requirePanel(!$("findingsPanel").hidden&&$("conclusion").textContent,"findings");
      }
      for(const f of options("feature")){
        changeMenu("feature",f);
        requirePanel($("profile").querySelector("table"),"sequence profile");
      }
    }
    render(true);changeMenu("feature",options("feature")[0]);
    if($("dataset").value==="large"){
      const ids=Object.keys(p.sample_depths.large).slice(0,30);
      p.sample_depths.boundary=Object.fromEntries(ids.map(s=>[s,[100,100]]));
      const a=new Map([
        ["workflows",{members:[[ids[0],"",5],[ids[1],"",4.9999999]]}],
        ["samples",{members:[[ids[0],ids[1],5]]}]
      ]);
      sampleSection("boundary",[{name:"Boundary",a}]);
      const rows=$("sampleRows").querySelectorAll("tbody tr");
      requirePanel(!$("pairGrid").hidden&&$("pairSearch").hidden&&rows.length===30,"30-sample heatmap");
      requirePanel(rows[0].classList.contains("flagged")&&!rows[1].classList.contains("flagged"),"unrounded threshold");
    }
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
    tables.write_rows(wells / "names.tsv", [dict(sample="0", label="North <inlet>")])
    sensitivity.sensitivity(named, wells, block_name="well")
    large = make(tmp_path, "large", n=31, extras=17)
    ungrouped = make(tmp_path, "ungrouped")
    a = make(tmp_path, "single", n=1, extras=97)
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
                "Consistency across pipelines",
                "No groups supplied",
                "of the variance among pipelines",
                "Read-sampling variation, estimated from split halves",
                "Pipeline / sample variance",
            ],
        ),
        (default, ["Independent sampling units", "Sampling depth"]),
        (
            named,
            ["Independent wells", "North &lt;inlet&gt; (0)"],
        ),
        (large, ["Find a pair"]),
        (ungrouped, ["No groups supplied", "Findings were not tested"]),
        (a, ["Sampling depth", "Sequence detail by sample"]),
        (b, ["Findings were not tested", "--case NAME"]),
        (c, ["ALDEx3 tested a versus b in 4 of 4", "Effect on findings"]),
        (dest, ["Cut length was the top DADA2", "3 of 3 datasets", "Setting ranges"]),
    ]:
        if folder != dest:
            check_matrix_exports(folder)
        path = folder / "report.html" if folder == dest else instrument_report(folder)
        for width in [1280, 390] if folder in [a, named, large] else [1280]:
            dom = (
                subprocess.run(
                    [
                        chrome,
                        "--headless",
                        f"--window-size={width},900",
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


def test_large_report_payload(tmp_path, monkeypatch):
    import base64
    import gzip

    monkeypatch.setattr(reports, "INLINE_LIMIT", 10)
    reports.studio(
        tmp_path / "report.html",
        dict(kind="joint"),
        {"sample": "A</script>", "value": 0.1234567},
    )
    html = (tmp_path / "report.html").read_text(encoding="utf8")
    assert '<script src="report.data.js">' in html
    blob = (tmp_path / "report.data.js").read_text(encoding="utf8").split('"')[1]
    data = json.loads(gzip.decompress(base64.b64decode(blob)))
    assert data["plot"] == {"sample": "A</script>", "value": 0.1235}
