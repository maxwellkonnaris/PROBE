import gzip
import json
import shutil
import subprocess
from collections import Counter
from types import SimpleNamespace

import pytest

from probe_sequencing import amplicons, extra_workflows, presence, sensitivity, tables


def test_mothur_recovers_full_contigs_and_combines_otus(tmp_path, monkeypatch):
    seq = "ACGT" * 40
    (tmp_path / "alignment.fasta.gz").write_bytes(gzip.compress(b">test\nA\n"))
    (tmp_path / "mothur.tsv").write_text("start\tend\tmax_length\n1\t250\t260\n")
    (tmp_path / "study.rep.fasta").write_text(
        f">r1\tOtu01|4|S0\n{seq[2:]}\n>r2\tOtu02|5|S0\n{seq[1:]}\n"
    )
    (tmp_path / "study.shared").write_text(
        "label Group numOtus Otu01 Otu02\n0.03 S0 2 4 5\n"
    )
    contigs = tmp_path / "study.trim.contigs.fasta"
    contigs.write_text(f">r1\n{seq[:20]}\n{seq[20:]}\n>r2 original\n{seq}\n")
    monkeypatch.setattr(extra_workflows.shutil, "which", lambda _: "/usr/bin/vsearch")
    monkeypatch.setattr(extra_workflows.reads, "records", lambda _: [])
    monkeypatch.setattr(
        extra_workflows.subprocess,
        "run",
        lambda *a, **kw: SimpleNamespace(returncode=0, stdout="", stderr=""),
    )
    counts, _ = extra_workflows.mothur(
        [dict(Accession="Lake", Fastq1="", Fastq2="")],
        dict(cutoff="0.03", maxhomop=8, diffs=2, dereplicate="t"),
        dict(seed=1, threads=1),
        tmp_path,
        tmp_path,
    )
    assert counts["Lake"] == {seq: 9}
    assert (
        "filter.seqs(fasta=current,vertical=T,trump=.)"
        in (tmp_path / "commands.batch").read_text()
    )
    data = {
        "mothur": {"final": counts},
        "DADA2": {"final": {"Lake": Counter({seq: 9})}},
    }
    design = [dict(run=w, workflow=w, role="choice") for w in data]
    assert len(amplicons.align_features(design, data, {})["features"]) == 1
    assert data["DADA2"] == data["mothur"]
    contigs.write_text(f">r1\n{seq}\n")
    with pytest.raises(ValueError, match="r2.*study.trim.contigs.fasta"):
        extra_workflows.mothur_representatives(tmp_path)


def test_warning_strict_threshold_all_workflows():
    names = ["DADA2", "UNOISE", "OTU", "Swarm", "mothur", "Deblur"]
    design = [dict(dataset="D", run=w, workflow=w, role="choice") for w in names]
    data = {
        w: {"final": {"Lake": {"X": 89, "Unassigned": 11, "Lost": 300}}} for w in names
    }
    notes = list(presence.warnings(design, data, set()))
    assert all(any(w + ": 11.00%" in note for note in notes) for w in names)
    data["mothur"]["final"]["Lake"] = {"X": 90, "Unassigned": 10}
    assert len(list(presence.warnings(design, data, set()))) == 5


A = "ACGT" * 24
B = A[:49] + "G" + A[50:]
C = "TGCA" * 24
D = "TTGC" * 24
E = "GATC" * 24


def make_report(tmp_path):
    src = tmp_path / "input"
    src.mkdir()
    design, counts = [], []

    def add(dataset, workflow, run, level, profile, role="choice"):
        design.append(
            dict(
                run=run,
                dataset=dataset,
                workflow=workflow,
                role=role,
                configuration=json.dumps({"cut": [workflow, level]}),
                reason="fixture",
                comparison="standard" if level == 1 else "cut",
            )
        )
        if profile:
            for sample in ("Lake", "River"):
                for feature, n in profile.items():
                    counts.append(
                        dict(
                            run=run,
                            sample=sample,
                            feature=feature,
                            count=0 if feature == E and sample == "River" else n,
                        )
                    )

    add("fresh", "DADA2", "a", 1, {A: 5, B: 1, C: 2, D: 1, E: 1, "Lost": 20})
    add("fresh", "DADA2", "b", 2, {A: 8, C: 2})
    add("fresh", "OTU", "c", 1, {A: 7, D: 1, C: 2, "Unassigned": 2})
    add("fresh", "Swarm", "d", 1, {A: 9, D: 1})
    add("fresh", "Swarm", "e", 2, {A: 9, D: 1})
    add("fresh", "mothur", "bad", 1, None)
    add("fresh", "Deblur", "norun", 1, None)
    add("fresh", "UNOISE", "empty", 1, {"Unassigned": 7})
    add("fresh", "OTU", "step", 2, {A: 10}, "matched")
    add("fresh", "OTU", "stress", 9, {E: 100}, "stress")
    for i, profile in enumerate([{A: 4, B: 3, C: 3}, {A: 7, C: 3}, {A: 10}], 1):
        add("solo", "OTU", "solo" + str(i), i, profile)
    tables.write_rows(src / "counts.tsv", counts)
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(
        src / "run_status.tsv",
        [dict(run="bad", status="failed", reason="program crashed")],
    )
    dest = tmp_path / "out"
    sensitivity.sensitivity(dest, src)
    return dest


def test_presence_and_denominators(tmp_path):
    dest = make_report(tmp_path)

    def read(name, d="fresh"):
        return [r for r in tables.rows(dest / (name + ".tsv")) if r["dataset"] == d]

    rows = {r["feature"]: r for r in read("feature_presence")}
    assert set(rows) == {A, B, C, D, E}
    assert rows[A]["group"] == "every pipeline"
    assert rows[C]["group"] == "some workflows"
    assert rows[C]["workflows_not_found"] == "Swarm"
    assert rows[C]["workflows_found"] == "DADA2+OTU"
    assert rows[D]["group"] == "every workflow, not every setting"
    assert rows[B]["group"] == "one pipeline only"
    assert rows[B]["DADA2_standard"] == "yes" and rows[B]["OTU_standard"] == "no"
    assert rows[B]["pipelines_found"] == "1" and rows[B]["pipelines_total"] == "5"
    assert rows[B]["samples_found"] == "2" and rows[E]["samples_found"] == "1"
    assert float(rows[B]["mean_reads_when_found"]) == 2
    assert float(rows[C]["mean_relative_abundance"]) == pytest.approx(
        ((0.2 + 2 / 9) / 4 + 0.2 / 2 + 0.2) / 3
    )
    for status, w in [
        ("failed", "mothur"),
        ("not_run", "Deblur"),
        ("not_comparable", "UNOISE"),
    ]:
        assert rows[C][w + "_standard"] == status.replace("_", " ")
        assert rows[C][w + "_" + status] == rows[C]["pipelines_" + status] == "1"
    assert "cut 1 → 2: disappears" in rows[E]["settings_that_change_it"]
    assert "not traceable" in rows[E]["read_fates"] and not rows[E]["finding"]
    assert len(read("feature_presence_by_sample")) == 10
    assert (
        next(
            r
            for r in read("feature_presence_by_sample")
            if r["sample"] == "River" and r["feature"] == E
        )["DADA2_found"]
        == "0"
    )
    assert {r["feature"]: r["group"] for r in read("feature_presence", "solo")} == {
        A: "every pipeline",
        B: "one pipeline only",
        C: "some settings",
    }
    assert not read("workflow_pairs", "solo")
    assert presence.category(2, 4, 1, 2) == "one workflow only"
    assert presence.category(1, 1, 1, 1) == "every pipeline"
    assert (
        next(r for r in read("settings_presence") if r["run_a"] == "a")["disappeared"]
        == "3"
    )
    assert (
        next(r for r in read("settings_presence") if r["run_a"] == "c")["disappeared"]
        == "2"
    )
    assert "OTU: 16.67%" in (dest / "report.html").read_text(encoding="utf8")
    for prefix in ["", "merged_"] if shutil.which("vsearch") else [""]:
        features = read(prefix + "feature_presence")
        if prefix:
            assert len(features) == 4 and B not in {r["feature"] for r in features}
            assert (
                next(
                    r for r in read(prefix + "settings_presence") if r["run_a"] == "a"
                )["disappeared"]
                == "2"
            )
        for version in ("any", "standard"):
            for kind in ("group", "combination"):
                summary = [
                    r
                    for r in read(prefix + "presence_summary")
                    if r["type"] == kind and r["version"] == version
                ]
                assert sum(int(r["features"]) for r in summary) == len(features)
                assert sum(
                    float(r["read_share_pct"]) for r in summary
                ) == pytest.approx(100)
            pairs = [
                r for r in read(prefix + "workflow_pairs") if r["version"] == version
            ]
            assert len(pairs) == 3

            def found(r, w):
                return (
                    r[w + "_standard"] == "yes"
                    if version == "standard"
                    else int(r[w + "_found"]) > 0
                )

            for pair in pairs:
                hits = Counter(
                    (found(r, pair["workflow_a"]), found(r, pair["workflow_b"]))
                    for r in features
                )
                assert [int(pair[k]) for k in ("both", "only_a", "only_b")] == [
                    hits[True, True],
                    hits[True, False],
                    hits[False, True],
                ]


def test_grouped_findings_and_trace_directions(tmp_path):
    design = [
        dict(
            run=run,
            dataset="D",
            role="choice",
            workflow="W",
            configuration=json.dumps({"cut": ["W", i]}),
            comparison="standard" if i == 0 else "cut",
        )
        for i, run in enumerate("ab")
    ]
    data = {"a": {"final": {"s": {"x": 4, "y": 3}}}, "b": {"final": {"s": {"z": 7}}}}
    sections = dict(
        run_status=[dict(run=r, status="finished") for r in data],
        conclusions=[
            dict(dataset="D", feature="x", conclusion="Disappears in some pipelines")
        ],
        read_fates=[
            dict(
                dataset="D",
                option_a="a",
                option_b="b",
                feature=f,
                fate=k,
                destination=t,
            )
            for f, k, t in [("x", "removed", "Lost"), ("y", "reassigned", "z")]
        ],
    )
    presence.write(None, tmp_path, design, data, sections, set())
    rows = {r["feature"]: r for r in tables.rows(tmp_path / "feature_presence.tsv")}
    assert rows["x"]["finding"] == "Disappears in some pipelines"
    assert rows["x"]["read_fates"] == "a → b: removed"
    assert rows["y"]["read_fates"] == "a → b: moved to z"
    assert "appears" in rows["z"]["settings_that_change_it"]
    assert rows["z"]["read_fates"] == "b → a: not traceable"
    (change,) = tables.rows(tmp_path / "settings_presence.tsv")
    assert change["appeared"] == "1" and change["disappeared"] == "2"
    assert (
        float(change["appeared_read_share_pct"])
        == float(change["disappeared_read_share_pct"])
        == 100
    )


def test_presence_report_in_chrome(tmp_path):
    chrome = shutil.which("google-chrome") or shutil.which("chromium")
    if not chrome or not shutil.which("vsearch"):
        pytest.skip("requires Chrome and VSEARCH")
    dest = make_report(tmp_path)
    page = tmp_path / "test.html"
    page.write_text(
        (dest / "report.html").read_text(encoding="utf8")
        + """
<script>
const check=(v,name)=>{if(!v)throw Error(name)};
const change=(id,v)=>{const menu=$(id);menu.value=v;menu.dispatchEvent(new Event("change"))};
const rows=()=>document.querySelectorAll("#presenceRows tbody tr");
try{
 check(!$("presence").hidden && $("presenceResolution").value==="merged" && rows().length===4,"merged");
 check($("comparisonWarnings").textContent.includes("OTU: 16.67%"),"warning");
 change("presenceVersion","standard");
 check($("presenceBars").querySelectorAll("i").length>1,"bars");
 change("presenceResolution","exact");
 check(rows().length===5,"exact");
 change("presenceFound","DADA2");change("presenceAbsent","Swarm");
 check(rows().length===3,"contrast");
 change("presenceGroup","one pipeline only");
 check(rows().length===2,"group");
 $("presenceRows").querySelector("th button").click();
 check(rows()[0].cells[0].textContent<rows()[1].cells[0].textContent,"sort");
 $("presenceSearch").value="GATC";$("presenceSearch").dispatchEvent(new Event("input"));
 check(rows().length===1,"search");
 rows()[0].click();
 check(rows()[1].textContent.includes("disappears") && rows()[1].textContent.includes("not traceable"),"detail");
 change("dataset","solo");
 check(rows().length===2 && !$("presenceStatus").textContent.includes("failed"),"dataset");
 document.body.textContent="presence passed";
}catch(e){document.body.textContent="Failed: "+e.message}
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
    assert ">presence passed</body>" in dom, dom[-400:]


@pytest.mark.parametrize("matched", [False, True])
def test_subread_estimates_keep_counts_without_presence(tmp_path, matched):
    src, dest = tmp_path / "in", tmp_path / "out"
    src.mkdir()
    design, counts = [], []
    roles = (
        {"choice": "mixed", "matched": "standard"}
        if matched
        else {"choice": "standard"}
    )
    for w in ("DADA2", "OTU"):
        for role, comparison in roles.items():
            run = w + role
            design.append(
                dict(
                    dataset="D",
                    workflow=w,
                    run=run,
                    role=role,
                    reason="fixture",
                    units="estimated_counts",
                    configuration=json.dumps({"cut": [w, role]}),
                    comparison=comparison,
                )
            )
            n = 2 if role == "matched" else 0.6
            for sample in ("lake", "river"):
                counts.append(dict(run=run, sample=sample, feature="x", count=n))
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(src / "counts.tsv", counts)
    sensitivity.sensitivity(dest, src)
    assert not list(tables.rows(dest / "feature_presence.tsv"))
    assert any(float(r["count"]) == 0.6 for r in tables.rows(dest / "counts.tsv"))
    data = presence.report_data(dest, design)
    if matched:
        assert data["D"]["exact"]["summary"][0][0] == "standard"
    else:
        assert not data


def test_one_read_threshold_in_one_sample(tmp_path):
    data = {
        "a": {"final": {"s": {"x": 0.6, "y": 2}, "t": {"x": 0.6, "y": 1}}},
        "b": {"final": {"s": {"x": 1, "y": 1}, "t": {"x": 0, "y": 1}}},
    }
    design = [
        dict(
            run=run,
            dataset="D",
            role="choice",
            workflow="W",
            configuration=json.dumps({"cut": ["W", run]}),
        )
        for run in data
    ]
    sections = {"run_status": [dict(run=r, status="finished") for r in data]}
    presence.write(None, tmp_path, design, data, sections, set())
    x, y = tables.rows(tmp_path / "feature_presence.tsv")
    assert x["pipelines_found"] == x["samples_found"] == "1"
    assert y["pipelines_found"] == "2"
    assert x["W_standard"] == "not run"


@pytest.mark.skipif(
    not shutil.which("mothur") or not shutil.which("vsearch"),
    reason="needs mothur and VSEARCH",
)
def test_native_mothur_restores_filtered_first_base(tmp_path):
    import random

    rng = random.Random(84)
    seqs = ["".join(rng.choices("ACGT", k=180)) for _ in range(5)]
    seqs[1] = "".join(
        "TGCA"["ACGT".index(c)] if i in (36, 61, 95, 120) else c
        for i, c in enumerate(seqs[0])
    )
    seqs[4] = seqs[4][1:]
    alignment = "".join(
        f">ref{i}\n{s}\n" for i, s in enumerate([*seqs[:4], "." + seqs[4]])
    )
    (tmp_path / "alignment.fasta.gz").write_bytes(gzip.compress(alignment.encode()))
    (tmp_path / "mothur.tsv").write_text("start\tend\tmax_length\n2\t179\t200\n")
    for side in (1, 2):
        with (tmp_path / f"{side}.fastq").open("w") as out:
            for i in range(100):
                seq = seqs[i % 5]
                read = (
                    seq[:125]
                    if side == 1
                    else seq[-125:][::-1].translate(str.maketrans("ACGT", "TGCA"))
                )
                out.write(f"@pair{i}\n{read}\n+\n{'I' * len(read)}\n")
    counts, _ = extra_workflows.mothur(
        [
            dict(
                Accession="Lake",
                Fastq1=tmp_path / "1.fastq",
                Fastq2=tmp_path / "2.fastq",
            )
        ],
        dict(cutoff="0.03", maxhomop=8, diffs=2, dereplicate="t"),
        dict(seed=1, threads=1),
        tmp_path,
        tmp_path,
    )
    assert sum(counts["Lake"].values()) == 100
    assert set(counts["Lake"]) <= set(seqs)
    assert any(
        s[1:] in next(tmp_path.glob("*.rep.fasta")).read_text().splitlines()
        for s in counts["Lake"]
        if len(s) == 180
    )


def test_native_relative_in_presence_and_cause(tmp_path):
    import random

    source = tmp_path / "reads"
    source.mkdir()
    a = "".join(random.Random(123).choices("ACGT", k=500))
    b = "".join(
        ("A" if base != "A" else "C") if i % 45 == 5 else base
        for i, base in enumerate(a)
    )
    assert sum(x != y for x, y in zip(a, b)) == 11
    tables.write_rows(
        source / "design.tsv",
        [
            dict(
                dataset="lake",
                run=w,
                role="choice",
                workflow=w,
                reason="fixture",
                configuration=json.dumps({"identity": [w, "0.97"]}),
            )
            for w in ("DADA2", "OTU")
        ],
    )
    tables.write_rows(
        source / "counts.tsv",
        [
            dict(run=w, sample="Lake", feature=f, count=n)
            for w, f, n in [
                ("DADA2", a, 500),
                ("DADA2", b, 490),
                ("DADA2", b + "ACGT", 10),
                ("OTU", a, 1000),
            ]
        ],
    )
    out = tmp_path / "report"
    sensitivity.sensitivity(out, source)
    (row,) = tables.rows(out / "feature_matches.tsv")
    assert row["sequence"] == b and row["closest_sequence"] == a
    assert float(row["identity_pct"]) == pytest.approx(97.8)
    assert row["differing_bases"] == "11"
    cause = f"OTU: probably counted with {row['closest_feature']} (97.8% identical)"
    assert row["cause"] == cause
    found = {r["feature"]: r for r in tables.rows(out / "feature_presence.tsv")}
    assert found[row["feature"]]["cause"] == cause
    html = (out / "report.html").read_text(encoding="utf-8")
    data = json.loads(html.split("const report=", 1)[1].split(", p=report.plot", 1)[0])
    assert (
        data["plot"]["sequences"]["lake"]["average"]["causes"][row["feature"]] == cause
    )


def test_global_distance_and_candidate_cutoffs():
    from probe_sequencing import sequence_matches

    distance = sequence_matches.global_distance("ACGT" * 25)
    assert distance("ACGT" * 25) == 0
    assert distance("T" + "ACGT" * 25) == 1
    assert distance("ACGT" * 24) == 4
    assert distance("CGTA" * 25) == 2
    a = "A" * 100
    b = "C" * 2 + a[2:]
    profiles = {"A": {("r1", a): 50}, "B": {("r2", b): 100}}
    for w, key, value, expected in [
        ("mothur", "cutoff", "0.03", "probably counted with A"),
        ("OTU", "identity", "0.99", "closest reported sequence: A"),
        ("UNOISE", "identity", "0.97", "closest reported sequence: A"),
    ]:
        rows = list(
            sequence_matches.matches(
                "D",
                profiles,
                {},
                {w: ["r1"], "DADA2": ["r2"]},
                {"r1": {key: (w, value)}, "r2": {}},
                {"A": 0.0009, "B": 0.001},
                {w: Counter(A=1), "DADA2": Counter(B=1)},
            )
        )
        assert len(rows) == 1 and expected in rows[0]["cause"]
