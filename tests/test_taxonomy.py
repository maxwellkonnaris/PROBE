import json
import random
import shutil
import subprocess
from collections import Counter

import numpy as np
import pytest

from probe_sequencing import aldex, sensitivity, study, tables, taxonomy


@pytest.fixture
def study_folder(tmp_path, monkeypatch):
    src = tmp_path / "reads"
    src.mkdir()
    (src / "taxonomy").mkdir()
    rng = random.Random(728)
    features = ["".join(rng.choices("ACGT", k=n)) for n in (160, 163, 164, 169)]
    design = [
        dict(
            dataset="study",
            run=w + str(i),
            workflow=w,
            reason="synthetic",
            role="choice",
            configuration=json.dumps({"cut": [w, i]}),
            baseline=int(i == 1),
        )
        for w in ("A", "B")
        for i in (1, 2)
    ]
    tables.write_rows(src / "design.tsv", design)
    tables.write_rows(
        src / "counts.tsv",
        (
            dict(run=r["run"], sample=s, feature=f, count=n)
            for j, r in enumerate(design)
            for s in ("north", "south", "west", "east")
            for f, n in zip(features, [10 + j, 20 - j, 30, 40])
        ),
    )
    monkeypatch.setattr(sensitivity, "runtime", lambda opts: {})
    called = []

    def classify(path, seqs, seed):
        assert seqs == sorted(features) and seed == 42
        called.append(path.name)
        names = {
            "rename.fa": ["Iris", "Iris", "Y", "Z"],
            "split.fa": ["X1", "X2", "Y", "Z"],
        }
        return {
            f: (["Bacteria", "P", "C", "O", "F", g], [100] * 5 + [b])
            for f, g, b in zip(
                features, names.get(path.name, ["X", "X", "Y", "Z"]), [99, 99, 65, 40]
            )
        }

    monkeypatch.setattr(taxonomy, "classify", classify)
    return src, called


def test_variance_split_workflow_weights():
    rng = np.random.default_rng(88)
    x = rng.random((4, 3, 2, 10))
    workflows = ["A", "B", "B", "B"]
    means, parts = taxonomy.components(x, workflows)
    expanded = x[[0, 0, 0, 1, 2, 3]]
    assert means == pytest.approx(expanded.mean(axis=(0, 1, 2)))
    assert parts.sum(axis=0) == pytest.approx(expanded.var(axis=(0, 1, 2)))
    identical = np.repeat(x[:, :1], 3, axis=1)
    assert np.all(taxonomy.components(identical, workflows)[1][2] == 0)
    assert study.weights(workflows)[0] == 0.5


def test_many_pipelines_preserve_constant_and_small_variances():
    x = np.zeros((400, 2, 2, 3))
    x[..., 0] = 1
    means, parts = taxonomy.components(x, ["A"] * len(x))
    assert np.array_equal(means, [1, 0, 0])
    assert not parts.any()

    # One read moves to another genus in half of these deep libraries.
    x[::2] = [1 - 1e-8, 1e-8, 0]
    means, parts = taxonomy.components(x, ["A"] * len(x))
    np.testing.assert_allclose(parts[1], [2.5e-17, 2.5e-17, 0], rtol=2e-8)
    assert not parts[[0, 2, 3, 4]].any()


def test_native_renames_and_depth(tmp_path, study_folder):
    src, called = study_folder
    baseline = tmp_path / "baseline"
    sensitivity.sensitivity(baseline, src)
    assert not (baseline / "taxonomy_assignments.tsv").exists()
    for name in [
        "a.fa",
        "rename.fa",
        "copy.fa.gz",
        "silva_nr99_v138.1_toGenus_trainset.fa.gz",
    ]:
        (src / "taxonomy" / name).write_text("fixture")
    out = tmp_path / "report"
    sensitivity.sensitivity(out, src)
    assert called == ["a.fa", "copy.fa.gz", "rename.fa"]
    for path in baseline.glob("*.tsv"):
        actual = (out / path.name).read_bytes()
        if actual.splitlines()[0].endswith(b"\tgenus"):
            actual = b"".join(line.rsplit(b"\t", 1)[0] + b"\n" for line in actual.splitlines())
        assert path.read_bytes() == actual, path.name
    for name in ("feature_presence", "feature_presence_by_sample", "counts", "cell_variability"):
        rows = list(tables.rows(out / (name + ".tsv")))
        assert {r["genus"] for r in rows} == {"X", "Y", "Unclassified"}
        assert all(r["feature"].startswith("SR-") for r in rows)
    assert not (out / "genus_findings.tsv").exists()
    pairs = [
        r
        for r in tables.rows(out / "taxonomy_pairs.tsv")
        if r["rank"] == "genus"
        and r["cutoff"] == "50"
        and r["first"] == "a.fa"
        and r["second"] == "rename.fa"
    ]
    assert [int(r["sequences"]) for r in pairs] == [1, 2, 0, 0, 1]
    assert sum(float(r["read_share_pct"]) for r in pairs) == pytest.approx(100)
    assignments = list(tables.rows(out / "taxonomy_assignments.tsv"))
    assert len(assignments) == 3 * 4 * 2
    assert all(len(json.loads(r["bootstraps"])) == 6 for r in assignments)
    variation = list(tables.rows(out / "genus_variability.tsv"))
    assert all(float(r["database"]) == 0 for r in variation)
    assert any(r["genus"] == "Iris / X" for r in variation)
    assert all(
        float(r["total_variance"])
        == pytest.approx(sum(float(r[k]) for k in taxonomy.PARTS))
        for r in variation
    )
    totals = Counter()
    for row in tables.rows(out / "taxonomy_counts.tsv"):
        totals[row["run"], row["sample"], row["database"], row["cutoff"]] += float(
            row["count"]
        )
        if row["genus"] == "Unclassified":
            assert float(row["count"]) == (40 if row["cutoff"] == "50" else 70)
    assert len(totals) == 4 * 4 * 3 * 2 and set(totals.values()) == {100}
    assert all(
        float(r["different_pct"]) == 0
        for r in tables.rows(out / "taxonomy_changes.tsv")
    )
    assert len([r for r in taxonomy.references(src, True) if r[-1]]) == 4


def test_one_reference_and_skip_candidates(tmp_path, study_folder):
    src, called = study_folder
    for name in [
        "rdp_18_toGenus_trainset.fa.gz",
        "gtdb_r226.fa",
        "gg2_2022_10.fa",
        "gtdb_r232.fa",
    ]:
        (src / "taxonomy" / name).write_text("fixture")
    out = tmp_path / "report"
    sensitivity.sensitivity(out, src)
    assert called == ["gtdb_r232.fa"]
    assert (out / "genus_counts.tsv").exists()
    assert all(
        float(r["database"]) == 0 for r in tables.rows(out / "genus_variability.tsv")
    )
    assert len(list(tables.rows(out / "taxonomy_databases.tsv"))) == 4
    assert "study · genus" in (out / "report.html").read_text(encoding="utf8").replace("\\u00b7", "·")


def test_split_and_grouped_fits(tmp_path, study_folder, monkeypatch, capsys):
    src, _ = study_folder
    for name in ["a.fa", "split.fa"]:
        (src / "taxonomy" / name).write_text("fixture")
    tables.write_rows(
        src / "groups.tsv",
        [
            dict(dataset="study", sample=s, group=g)
            for s, g in zip(("north", "south", "west", "east"), "aabb")
        ],
    )
    calls = []

    def fit(
        features, samples, values, groups, case, control, pairs, draws, gamma, seed
    ):
        assert gamma == 0.5 and case == "b" and control == "a"
        assert all(sum(col) == 100 for col in zip(*values))
        calls.append(1)
        return (
            [dict(feature=f, mean_log2_effect=1, p_adj_bh=0.01) for f in features],
            {},
            [],
        )

    monkeypatch.setattr(aldex, "runtime", lambda: {})
    monkeypatch.setattr(aldex, "compare", fit)
    out = tmp_path / "report"
    sensitivity.sensitivity(out, src)
    assert "16 genus ALDEx3 fits" in capsys.readouterr().err and len(calls) == 16
    found = list(tables.rows(out / "genus_findings.tsv"))
    assert all(r["every_pipeline_database_cutoff"] == "no" for r in found)
    assert any(r["every_database"] == "positive" for r in found)
    assert any(r["every_pipeline_database"] == "positive" for r in found)
    assert any(
        r["group"] == "split or combined" and r["sequences"] == "2"
        for r in tables.rows(out / "taxonomy_pairs.tsv")
    )
    assert taxonomy.direction([1, 1]) == "positive"
    assert taxonomy.direction([1, None]) == "incomplete"
    assert taxonomy.direction([1, -1]) == "no"


def test_taxonomy_browser(tmp_path, study_folder):
    chrome = shutil.which("google-chrome") or shutil.which("chromium")
    if not chrome:
        pytest.skip("needs Chrome")
    src, _ = study_folder
    for name in ["a.fa", "split.fa", "rename.fa"]:
        (src / "taxonomy" / name).write_text("fixture")
    out = tmp_path / "report"
    sensitivity.sensitivity(out, src)
    page = tmp_path / "test.html"
    page.write_text(
        (out / "report.html").read_text(encoding="utf8")
        + """
<script>
try{
const check=(v,msg)=>{if(!v)throw Error(msg)};
check(!$("taxonomy").hidden&&$("taxRank").value==="genus"&&$("taxCut").value==="50","defaults");
check($("genusSource").textContent.includes("a.fa"),"source");
for (const id of ["matrixGrid","presenceRows","uFeature","sequenceRows","feature"]) {
 check(/SR-[a-f0-9]{12} · X/.test($(id).textContent),id+" genus");
 check($(id).textContent.includes(" · Unclassified"),id+" unknown");
}
$("presenceSearch").value="Unclassified";$("presenceSearch").oninput();
check($("presenceRows").querySelectorAll("tbody tr").length===1,"genus search");
for(const rank of ["family","phylum","genus"]){
 $("taxRank").value=rank;$("taxRank").onchange();
 $("taxCut").value="80";$("taxCut").onchange();
 $("taxPair").selectedIndex=2;$("taxPair").onchange();
 check($("taxGroups").querySelectorAll("tbody tr").length===5,"pairs");
 check($("taxBars").childElementCount>0,"bars");
}
$("taxSearch").value="iris";$("taxSearch").oninput();
$("taxTable").querySelector("button").click();
check($("taxTable").querySelector(".taxDetail").textContent.includes("rename.fa"),"names");
check(/[ACGT]{160}/.test($("taxTable").textContent),"members");
document.body.textContent="taxonomy passed";
}catch(e){document.body.textContent="failed "+e.message}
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
    assert ">taxonomy passed</body>" in dom, dom[-350:]


def test_verified_calls_reused_on_replay(tmp_path, study_folder):
    from probe_sequencing import pipelines

    src, called = study_folder
    (src / "taxonomy" / "custom.fa").write_text("fixture")
    first, second = tmp_path / "first", tmp_path / "second"
    sensitivity.sensitivity(first, src)
    pipelines.replay(first, second, src)
    assert called == ["custom.fa"]
    for path in first.glob("*.tsv"):
        assert path.read_bytes() == (second / path.name).read_bytes()


def test_synonyms_and_mixed_coverage():
    raw = {}
    for cut in (50, 80):
        raw["a", cut] = ["Alpha", "Alpha", taxonomy.UNKNOWN]
        raw["b", cut] = ["Other", taxonomy.UNKNOWN, taxonomy.UNKNOWN]
    labels, members = taxonomy.reconcile(
        raw, ["a", "b"], {("genus", "b", "Other"): "Alpha"}, "genus"
    )
    assert labels["a", 50][0] == labels["b", 50][0] == "Alpha"
    assert list(
        taxonomy.pair_groups(
            raw["a", 50], raw["b", 50], members["a", 50], members["b", 50]
        )
    ) == [1, 3, 4]


@pytest.mark.parametrize(
    "right,expected,groups",
    [
        (["X"] * 10, 0, [10, 0, 0, 0, 0]),
        (["Y"] * 10, 0, [0, 10, 0, 0, 0]),
        (["X"] * 9 + [""], 10, [9, 0, 0, 1, 0]),
        (["X"] * 9 + ["Y"], 10, [9, 0, 1, 0, 0]),
        (["Y"] * 9 + [""], 10, [0, 9, 0, 1, 0]),
        (["Y"] * 6 + ["Z"] * 4, 100, [0, 0, 10, 0, 0]),
    ],
)
def test_ten_equal_sequences(tmp_path, right, expected, groups):
    features = list("abcdefghij")
    calls = {
        (db, cut): {f: [""] * 5 + [g] for f, g in zip(features, names)}
        for db, names in [("A", ["X"] * 10), ("B", right)]
        for cut in taxonomy.CUTS
    }
    rows = {}
    taxonomy.rank_view(
        "genus",
        "test",
        ["A", "B"],
        calls,
        features,
        [{"workflow": "w", "run": "r"}],
        {"r": {"sample": dict.fromkeys(features, 1)}},
        ["sample"],
        50,
        {},
        lambda key, row: rows.setdefault(key, []).append(row),
        {},
        tmp_path,
    )
    assert [r["different_pct"] for r in rows["taxonomy_changes"]] == pytest.approx(
        [expected] * 2
    )
    assert [r["sequences"] for r in rows["taxonomy_pairs"]] == groups * 2
    assert [r["read_share_pct"] for r in rows["taxonomy_pairs"]] == pytest.approx(
        [n * 10 for n in groups] * 2
    )
    assert all(" [" not in r["genus"] for r in rows["genus_variability"])
    if expected == 0:
        assert all(r["database"] == 0 for r in rows["genus_variability"])


def test_renames_do_not_collapse_distinct_names():
    raw = {
        (db, cut): names
        for cut in taxonomy.CUTS
        for db, names in [("a", ["Alpha", "Beta"]), ("b", ["Beta", "Alpha"])]
    }
    for aliases in ({}, {("genus", "a", "Alpha"): "Beta"}):
        labels, _ = taxonomy.reconcile(raw, ["a", "b"], aliases, "genus")
        assert labels == raw


def test_strict_cutoff_cannot_rename_a_split():
    raw = {
        ("a", 50): ["X", "X"],
        ("b", 50): ["Y", "Z"],
        ("a", 80): ["X", taxonomy.UNKNOWN],
        ("b", 80): ["Y", taxonomy.UNKNOWN],
    }
    labels, _ = taxonomy.reconcile(raw, ["a", "b"], {}, "genus")
    assert labels == raw


def test_explicit_alias_changes_only_the_named_assignment():
    raw = {
        (db, cut): names
        for cut in taxonomy.CUTS
        for db, names in [("a", ["Alpha", "Alpha"]), ("b", ["Beta", "Gamma"])]
    }
    labels, _ = taxonomy.reconcile(
        raw, ["a", "b"], {("genus", "b", "Beta"): "Alpha"}, "genus"
    )
    assert labels["a", 50] == ["Alpha", "Alpha"]
    assert labels["b", 50] == ["Alpha", "Gamma"]


def test_third_database_prevents_accidental_merge():
    raw = {
        (db, cut): names
        for cut in taxonomy.CUTS
        for db, names in [("a", ["X", "X"]), ("b", ["Y", "Y"]), ("c", ["X", "Y"])]
    }
    labels, _ = taxonomy.reconcile(raw, ["a", "b", "c"], {}, "genus")
    assert labels == raw


def test_offline_tour_uses_simulated_calls(tmp_path, monkeypatch):
    from probe_sequencing import example, pipelines

    monkeypatch.setattr(
        taxonomy, "classify", lambda *_: pytest.fail("external classifier")
    )
    root = tmp_path / "tour"
    example.demo(root)
    for name in ["feature_presence", "abundance_uncertainty", "genus_variability"]:
        assert list(tables.rows(root / (name + ".tsv")))
    groups = [
        int(r["sequences"])
        for r in tables.rows(root / "taxonomy_pairs.tsv")
        if r["rank"] == "genus" and r["cutoff"] == "50"
    ]
    assert groups == [1, 1, 1, 1, 0]
    assert "Simulated" in (root / "report.html").read_text(encoding="utf-8")
    replay = tmp_path / "repeat"
    pipelines.replay(root, replay)
    for path in root.glob("*.tsv"):
        assert path.read_bytes() == (replay / path.name).read_bytes()
