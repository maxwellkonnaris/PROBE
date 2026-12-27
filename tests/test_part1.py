"""Part 1 contracts, exercised with generated reads and small count tables."""

import json
from collections import Counter
from types import SimpleNamespace

import pytest

from probe_sequencing import (
    amplicons,
    cleanup,
    extra_workflows,
    settings,
    tables,
    workflows,
)


def plan(tmp_path, **overrides):
    for mate in (1, 2):
        (tmp_path / f"x_R{mate}.fq").write_text(
            f"@a/{mate}\n" + "ACGT" * 35 + "\n+\n" + "I" * 100 + "#" * 40 + "\n"
        )
    options = dict(
        only=workflows.NAMES,
        amplicon_length=140,
        max_pipelines=4096,
        seed=2,
        plan_only=True,
        no_workflow_splits=True,
    )
    return workflows.plan(tmp_path, {**options, **overrides}, [])


def test_main_rules_candidates_and_geometry(tmp_path):
    _, design, levels, _ = plan(tmp_path)
    assert all(r["source"] for r in levels if r["tier"] == "main")
    assert {r["workflow"] for r in design if r["baseline"]} == set(workflows.NAMES)
    assert {r["role"] for r in design} == {"choice", "matched", "lulu"}
    rules = [r for r in levels if r["source"] == "PROBE rule"]
    assert {r["setting"] for r in rules} == {"truncation", "trim_length", "support"}
    assert all(r["tier"] == "main" and r["source_type"] == "PROBE rule" for r in rules)
    assert [r["value"] for r in rules if r["setting"] == "truncation"] == [
        "100:100",
        "80:80",
        "120:120",
    ]
    assert not any(r["source"] == "source not checked" for r in levels)
    candidates = {
        (r["workflow"], r["setting"], r["value"])
        for r in levels
        if r["tier"] == "candidate"
    }
    _, with_extras, _, _ = plan(tmp_path, include_candidates=True)
    assert design == [r for r in with_extras if r["role"] != "stress"]
    assert len(candidates) == sum(r["role"] == "stress" for r in with_extras)
    for row in with_extras:
        cfg = json.loads(row["configuration"])
        hits = sum((row["workflow"], k, v) in candidates for k, (_, v) in cfg.items())
        assert hits == int(row["role"] == "stress")
    _, _, trimmed, _ = plan(tmp_path, amplicon_length=180)
    assert [r["value"] for r in trimmed if r["setting"] == "truncation"] == [
        "100:100",
        "120:120",
    ]


def test_tampered_levels_are_rejected(tmp_path):
    file = tmp_path / "workflows.tsv"
    file.write_text(
        "workflow\tsetting\tvalue\treason\tsource\nOTU\tidentity\t0.97\tstandard\t\n"
    )
    with pytest.raises(ValueError, match="source"):
        plan(tmp_path)
    file.write_text(
        "workflow\tsetting\tvalue\treason\tsource\nOTU\tminsize\t8\tstandard\ttest\n"
    )
    with pytest.raises(ValueError, match="tier"):
        plan(tmp_path)


@pytest.mark.parametrize(
    "w,exe",
    [
        ("DADA2", "Rscript"),
        ("UNOISE", "vsearch"),
        ("OTU", "vsearch"),
        ("Swarm", "swarm"),
        ("mothur", "mothur"),
        ("Deblur", "qiime"),
    ],
)
def test_missing_program_names_owner(monkeypatch, tmp_path, w, exe):
    monkeypatch.setattr(cleanup.shutil, "which", lambda p: None if p == exe else p)
    with pytest.raises(ValueError, match=f"{w} needs {exe}"):
        cleanup.preflight(tmp_path, [w], [], {}, [])


def test_deblur_matching_uses_measured_length_not_200(tmp_path):
    prefix = "ATGC" * 55
    assert extra_workflows.coverage_cut({219: 1, 220: 1, 230: 8}) == 220
    design = [
        dict(run=w, role="choice", workflow=w, step="joint")
        for w in ("Deblur", "mothur")
    ]
    matrices = {
        "Deblur": {"final": {"x": Counter({prefix: 13})}},
        "mothur": {"final": {"x": Counter({prefix + "AAA": 7, prefix + "TTT": 6})}},
    }
    assert (
        list(workflows.full_length(design, matrices))[0]["count"] == "different length"
    )
    region = amplicons.align_features(design, matrices, {})
    assert matrices["Deblur"] == matrices["mothur"]
    assert list(matrices["Deblur"]["final"]["x"].values()) == [13]
    assert prefix in region["features"].values()


def test_mothur_and_shared_taxonomy(tmp_path):
    (tmp_path / "taxonomy.tsv").write_text(
        "feature\tlineage\na\tArchaea\nb\tBacteria;Chloroplast\nc\tEukaryota\n"
    )
    original = {"library": Counter(a=8, b=4, c=3)}
    opts = dict(study_folder=tmp_path)
    for remove, expected in [(False, {"a": 8}), (True, {})]:
        cleaned, _ = cleanup.apply(
            original, [], {"non_target": "extended"}, dict(opts, remove_archaea=remove)
        )
        assert cleaned["library"] == expected
    assert original["library"] == dict(a=8, b=4, c=3)
    for length, diffs in [(89, "1"), (230, "2"), (253, "2"), (399, "3"), (400, "4")]:
        _, menu, _ = settings.levels_for(
            "mothur", tmp_path, dict(amplicon_length=length), True, []
        )
        assert menu["diffs"] == [diffs] and menu["dereplicate"] == ["t", "f"]


def test_cleanup_reuses_the_same_parent_and_keeps_runs_separate(monkeypatch, tmp_path):
    calls = []
    libs = [dict(Accession=s, batch=b) for s, b in zip("abc", "112")]

    def fake(*args):
        calls.append(1)
        return {s: Counter(x=n) for s, n in zip("abc", (1000, 1, 1))}, {
            s: {} for s in "abc"
        }

    monkeypatch.setattr(workflows, "native", fake)
    design = [
        dict(
            run=mode,
            role="choice",
            workflow="mothur",
            configuration=json.dumps({"uncross2": ["mothur", mode]}),
        )
        for mode in ["off", "0.01"]
    ]
    opts = {}
    matrices, _, _, errors = workflows.run_grid(
        {"choice": libs},
        design,
        opts,
        [dict(sample=s, available=1000) for s in "abc"],
        {},
    )
    assert not errors and calls == [1]
    assert matrices["off"]["final"]["b"]["x"] == 1
    assert matrices["0.01"]["final"]["b"]["x"] == 0
    assert matrices["0.01"]["final"]["c"]["x"] == 1
    assert opts["parents"] == {"off": "off", "0.01": "off"}


def test_binned_warning_and_shared_inputs(tmp_path, monkeypatch, capsys):
    (tmp_path / "primers.tsv").touch()
    (tmp_path / "negatives.tsv").write_text("sample\nblank\n")
    opts = dict(index_design="combinatorial", length_range="100:200")
    _, menu, _ = settings.levels_for("DADA2", tmp_path, opts, True, ["120:120"])
    assert menu["uncross2"] == ["off", "0.03"]
    assert menu["decontam"] == ["0.1", "0.5"]
    assert menu["primers"] == ["discard:0.1", "keep:0.1"]
    assert menu["merged_length"] == ["off", "100:200"]
    monkeypatch.setattr(cleanup.shutil, "which", lambda p: p)
    monkeypatch.setattr(
        cleanup.subprocess,
        "run",
        lambda *a, **kw: SimpleNamespace(returncode=0, stdout="no-binned\n"),
    )
    cleanup.preflight(
        tmp_path,
        ["DADA2"],
        [],
        opts,
        [dict(Accession="blank"), dict(Accession="study", bins="7:27:40")],
    )
    assert "makeBinnedQualErrfun" in capsys.readouterr().err


def test_merged_deblur_uses_coverage_and_reuses_cut_for_halves(monkeypatch, tmp_path):
    calls = []

    def fake(args, folder):
        calls.append(args)
        if args[0] == "vsearch":
            path = args[args.index("--fastqout") + 1]
            lengths = (
                [90, 110, 120, 120, 120, 120, 120, 120, 120, 120]
                if folder.name == "main"
                else [120] * 5
            )
            path.write_text(
                "".join(
                    f"@{i}\n" + "A" * n + "\n+\n" + "I" * n + "\n"
                    for i, n in enumerate(lengths)
                )
            )
        if args[0] == "biom":
            (folder / "sequences").mkdir()
            (folder / "sequences/dna-sequences.fasta").write_text(
                ">x\n" + "A" * 110 + "\n"
            )
            (folder / "counts.tsv").write_text("#OTU ID\tS0\nx\t2.0\n")

    monkeypatch.setattr(extra_workflows, "invoke", fake)
    opts = dict(threads=1)
    for name in ["main", "half"]:
        folder = tmp_path / name
        folder.mkdir()
        extra_workflows.deblur(
            [dict(Accession="sample", Fastq1="F", Fastq2="R")],
            dict(input="merged", max_diffs="5", trim_length="90%", min_reads="10"),
            opts,
            folder,
        )
        assert "merged0.fq" in (folder / "manifest.tsv").read_text()
    assert [r["trim_length"] for r in opts["trim_log"]] == [110, 110]
    assert [c[c.index("--p-trim-length") + 1] for c in calls if "denoise-16S" in c] == [
        110,
        110,
    ]


def test_split_cleanup_uses_all_four_steps_in_order(tmp_path, monkeypatch):
    (tmp_path / "taxonomy.tsv").write_text(
        "feature\tlineage\nA\tBacteria\nB\tMitochondria\n"
    )
    calls = []

    def fake(counts, mode, opts, tmp):
        calls.append((mode, dict(counts["x"])))
        return counts

    monkeypatch.setattr(cleanup, "r_filter", fake)
    cleaned, steps = cleanup.apply(
        {"x": Counter(A=8, B=4)},
        [dict(Accession="x", batch="one")],
        dict(non_target="organelles", decontam="0.1", uncross2="0.05", lulu="defaults"),
        dict(study_folder=tmp_path),
    )
    assert cleaned["x"] == {"A": 8}
    assert calls == [("0.1", {"A": 8}), ("lulu", {"A": 8})]
    assert list(steps["x"]) == list(settings.CLEANUP)


def test_repository_synthetic_dada2_counts(tmp_path):
    import shutil
    import subprocess

    if (
        not shutil.which("Rscript")
        or subprocess.run(
            [
                "Rscript",
                "--vanilla",
                "-e",
                'quit(status=as.integer(!requireNamespace("dada2",quietly=TRUE)))',
            ],
            capture_output=True,
        ).returncode
    ):
        pytest.skip("R with DADA2 is not installed")
    _, samples, truth, reference = next(amplicons.synthetic(42))
    for sample, pairs in samples.items():
        for mate in [1, 2]:
            with (tmp_path / f"{sample}_R{mate}.fastq").open("wb") as out:
                for j, pair in enumerate(pairs):
                    seq, q = pair[mate - 1]
                    out.write(b"@read%d/%d\n%s\n+\n%s\n" % (j, mate, seq, q))
    for mate in (1, 2):
        (tmp_path / f"blank_R{mate}.fastq").write_text(
            f"@x/{mate}\n" + "A" * 72 + "\n+\n" + "!" * 72 + "\n"
        )
    opts = dict(
        only=["DADA2"],
        seed=42,
        threads=1,
        amplicon_length=100,
        baseline_only=True,
        no_workflow_splits=True,
        max_pipelines=10,
        study_folder=tmp_path,
    )
    inventory = []
    libs, design, _, _ = workflows.plan(tmp_path, opts, inventory)
    assert libs[0]["bins"] == "0:5:27:33:38/0:5:27:33:38"
    matrices, tracking, _, errors = workflows.execute(libs, design, opts, inventory, {})
    assert not errors
    assert matrices["W00001"]["final"].pop("blank") == {"Lost": 1}
    assert (
        next(r for r in tracking if r["sample"] == "blank" and r["step"] == "filtered")[
            "reads_out"
        ]
        == 0
    )
    for sample, c in matrices["W00001"]["final"].items():
        assert {reference[f]: n for f, n in c.items() if n} == truth[sample]


def test_v4_cut_cap_and_missing_programs(tmp_path, monkeypatch, capsys):
    from probe_sequencing import sensitivity

    folder = tmp_path / "reads"
    folder.mkdir()
    for mate in (1, 2):
        (folder / f"library_R{mate}.fq").write_text(
            f"@r/{mate}\n" + "A" * 229 + "\n+\n" + "I" * 229 + "\n"
        )
    (folder / "taxonomy.tsv").write_text("feature\tlineage\nA\tArchaea\n")
    monkeypatch.setattr(cleanup.shutil, "which", lambda name: None)
    dest = tmp_path / "plan"
    sensitivity.sensitivity(
        dest, folder, workflows=True, plan_only=True, amplicon_length=253
    )
    levels = list(tables.rows(dest / "workflow_levels.tsv"))
    assert [r["value"] for r in levels if r["setting"] == "truncation"] == [
        "219:219",
        "199:199",
        "179:179",
    ]
    assert not any("uchime_ref" in r["value"] for r in levels)
    assert (
        sum(r["reason"] == "not varied: no chimera reference supplied" for r in levels)
        == 3
    )
    assert {r["tier"] for r in levels if r["value"] == "extended"} == {"main"}
    assert next(r for r in levels if r["setting"] == "diffs")["value"] == "2"
    issues = (dest / "requirements.tsv").read_text()
    assert all(
        x in issues
        for x in [
            "mothur.tsv",
            "alignment.fasta.gz",
            "vsearch",
            "lulu",
            "Rscript",
            "qiime",
        ]
    )
    assert "mothur.tsv" in capsys.readouterr().err
    (folder / "chimera.fa").touch()
    assert any(
        "uchime_ref" in r["value"]
        for r in settings.catalog("OTU", folder, {}, True, [])
    )


def test_negative_counts_separate_before_summaries(tmp_path):
    from probe_sequencing import sensitivity

    folder = tmp_path / "reads"
    folder.mkdir()
    (folder / "negatives.tsv").write_text("sample\nblank\n")
    tables.write_rows(
        folder / "design.tsv",
        [
            dict(
                run=w,
                dataset="D",
                workflow=w,
                configuration=json.dumps({"x": [w, 1]}),
                reason="test",
            )
            for w in ["one", "two"]
        ],
    )
    tables.write_rows(
        folder / "counts.tsv",
        [
            dict(run=w, sample=s, feature=f, count=n)
            for w in ["one", "two"]
            for s, f, n in [("A", "f", 4), ("B", "f", 6), ("blank", "unique", 999)]
        ],
    )
    dest = tmp_path / "out"
    sensitivity.sensitivity(dest, folder)
    assert {r["sample"] for r in tables.rows(dest / "negative_counts.tsv")} == {"blank"}
    for name in (
        "native_counts",
        "cell_variability",
        "sample_metrics",
        "effect_points",
        "taxon_sources",
    ):
        text = (dest / (name + ".tsv")).read_text()
        assert "blank" not in text and "unique" not in text


def test_mothur_crash_keeps_exit_and_last_output(tmp_path, monkeypatch):
    import gzip

    (tmp_path / "alignment.fasta.gz").write_bytes(gzip.compress(b">test\nA\n"))
    (tmp_path / "mothur.tsv").write_text("start\tend\tmax_length\n1\t250\t260\n")
    monkeypatch.setattr(extra_workflows.shutil, "which", lambda _: "/usr/bin/vsearch")
    monkeypatch.setattr(
        extra_workflows.subprocess,
        "run",
        lambda *a, **kw: SimpleNamespace(
            returncode=-11, stdout="working\nlast line", stderr=""
        ),
    )
    with pytest.raises(ValueError, match="exit code -11.*last line"):
        extra_workflows.mothur(
            [],
            dict(cutoff="0.03", maxhomop=8, diffs=2, dereplicate="t"),
            dict(seed=1, threads=1),
            tmp_path,
            tmp_path,
        )


def test_short_overlap_cut(tmp_path):
    def cuts(lengths):
        for i, n in enumerate(lengths, 1):
            (tmp_path / f"x_R{i}.fq").write_text(
                f"@r/{i}\n" + "A" * n + "\n+\n" + ("I" if i == 2 else "D") * n + "\n"
            )
        inventory = []
        _, _, levels, _ = workflows.plan(
            tmp_path,
            dict(only=["DADA2"], amplicon_length=428, seed=1, max_pipelines=4096),
            inventory,
        )
        return [r["value"] for r in levels if r["setting"] == "truncation"], inventory[
            0
        ]

    assert cuts((234, 230))[0] == ["224:224"]
    options, row = cuts((222, 220))
    assert options == ["222:220"] and "14 bases" in row["overlap_warning"]
    with pytest.raises(ValueError, match="200.*200.*428.*40 bases"):
        cuts((200, 200))
