import json
import shutil
from collections import defaultdict

import numpy as np
import pytest

from probe_sequencing import (
    diagnostics,
    extra_workflows,
    preparation,
    reads,
    sensitivity,
    tables,
    workflows,
)


def test_fixed_grid_null_and_known_log_ratios():
    configs = [dict(a=("M", a), b=("M", b)) for a in (-1, 1) for b in (-1, 1)] * 2
    groups = {"A": range(4), "B": range(4, 8)}
    assert all(
        v == 0
        for _, _, v in diagnostics.breakdown(
            dict.fromkeys(range(8), 0.1), groups, configs
        )
    )
    rng = np.random.default_rng(32)
    ratios = {}
    for i, c in enumerate(configs):
        a, b = c["a"][1], c["b"][1]
        value = 0.5 * (1 if i < 4 else -1) + 0.3 * a + 0.2 * b + 0.1 * a * b
        x, y = rng.multinomial(
            1_000_000, [1 / (1 + 2 ** (-2 * value)), 1 / (1 + 2 ** (2 * value))]
        )
        ratios[i] = np.log2(x / y) / 2
    parts = defaultdict(float)
    for _, k, v in diagnostics.breakdown(ratios, groups, configs):
        parts[k] += v
    assert dict(parts) == pytest.approx(
        {"Between workflows": 0.25, "a": 0.09, "b": 0.04, "Interactions": 0.01},
        abs=0.004,
    )
    assert sum(parts.values()) == pytest.approx(np.var(list(ratios.values())))


def test_permutation_breaks_setting_signal():
    configs = [{"signal": ("A", i % 2), "other": ("A", i // 2)} for i in range(64)]
    rng = np.random.default_rng(41)

    def signal(x):
        parts = diagnostics.breakdown(dict(enumerate(x)), {"A": range(64)}, configs)
        return next(v for _, k, v in parts if k == "signal")

    x = np.arange(64) % 2
    assert signal(x) == 0.25
    assert np.mean([signal(rng.permutation(x)) for _ in range(100)]) < 0.01


def test_per_sample_moments_include_zeroes_and_weight_workflows_equally():
    out = defaultdict(list)
    full = [
        {"s": {"y": 10}, "t": {"z": 2}},
        {"s": {"x": 4, "y": 16}, "t": {"z": 2}},
        {"s": {"x": 8, "y": 2}, "t": {"z": 2}},
    ]
    diagnostics.cells(
        "D",
        ["a", "b", "c"],
        {"A": [0, 1], "B": [2]},
        [{"cut": ("A", 1)}, {"cut": ("A", 2)}, {"pool": ("B", 1)}],
        full,
        ["s", "t"],
        [],
        set(),
        out,
    )
    by = {(r["sample"], r["feature"]): r for r in out["cell_variability"]}
    row = by["s", "x"]
    for key, values in [("count", [0, 4, 8]), ("relative", [0, 0.2, 0.8])]:
        # Expanding the singleton workflow twice gives a separate balanced oracle.
        expanded = np.array(values + [values[-1]])
        between = np.var([np.mean(values[:2]), values[-1]])
        assert row[key + "_mean"] == pytest.approx(expanded.mean())
        assert row[key + "_variance"] == pytest.approx(expanded.var())
        assert row[key + "_sd"] == pytest.approx(expanded.std())
        assert row[key + "_sd_over_mean"] == pytest.approx(
            expanded.std() / expanded.mean()
        )
        assert row[key + "_min"] == 0 and row[key + "_max"] == values[-1]
        assert json.loads(row[key + "_workflow_means"]) == pytest.approx(
            {"A": values[1] / 2, "B": values[-1]}
        )
        assert row[key + "_workflow_pct"] == pytest.approx(
            100 * between / expanded.var()
        )
        assert row[key + "_settings_pct"] == pytest.approx(
            100 * (1 - between / expanded.var())
        )
        for feature in ["x", "z"]:
            constant = by["t", feature]
            assert constant[key + "_variance"] == 0
            assert (
                constant[key + "_workflow_pct"] == constant[key + "_settings_pct"] == ""
            )
        assert by["t", "x"][key + "_sd_over_mean"] == ""
        assert by["t", "z"][key + "_sd_over_mean"] == 0
    first, second = [
        diagnostics.sample_depth("D", sample, full, {"A": [0, 1], "B": [2]})
        for sample in ("s", "t")
    ]
    assert first["depth_mean"] == 12.5
    assert first["depth_sd"] == pytest.approx(np.std([10, 20, 10, 10]))
    assert second["depth_mean"] == 2 and second["depth_sd"] == 0


def test_split_noise_and_absence_are_separate():
    out = defaultdict(list)
    configs = [{"pool": ("A", i)} for i in range(2)]
    full = [
        {"s": {"a": 8, "b": 2}, "t": {"r": 1}},
        {"s": {"a": 2, "b": 8, "z": 1}, "t": {"r": 1}},
    ]
    halves = [
        [{"s": {"a": 4, "b": 1}, "t": {}}] * 2,
        [{"s": {"a": 1, "b": 4}, "t": {}}] * 2,
    ]
    diagnostics.cells(
        "D", ["x", "y"], {"A": [0, 1]}, configs, full, ["s", "t"], halves, set(), out
    )
    by = {(r["sample"], r["feature"]): r for r in out["cell_variability"]}
    assert by["s", "a"]["sd_ratio"] == pytest.approx(1)
    assert by["s", "r"]["observed_zero"] == 2
    assert by["s", "z"]["not_represented"] == 1
    assert by["s", "z"]["pair_agreement"] == 0
    assert by["s", "z"]["log2_sd"] == ""
    assert by["t", "r"]["log2_sd"] == ""
    assert by["t", "r"]["split_sd"] == ""


def test_matching_uses_fixed_coordinates_and_preserves_reads():
    seq = "ACGT" * 25

    def audit(a, b):
        out = defaultdict(list)
        diagnostics.matching(
            "D",
            ["x", "y"],
            [{"s": {a: 5}}, {"s": {b: 4, "c": 2}}],
            out,
            {a: seq, b: "TTT" + seq[3:], "c": "G" * 100},
        )
        return [(r["reads"], r["shared_reads"]) for r in out["matching_audit"]]

    assert audit("a", "b") == audit("z", "q") == [(5, 0), (6, 0), (5, 5), (6, 4)]


def test_baseline_and_stress_roundtrip(tmp_path):
    folder = tmp_path / "input"
    folder.mkdir()
    for k in (1, 2):
        (folder / f"S_R{k}.fastq").write_text(
            f"@a/{k}\n" + "ACGT" * 30 + "\n+\n" + "I" * 120 + "\n"
        )
    opts = dict(
        workflows=True,
        plan_only=True,
        amplicon_length=170,
        dada2=True,
        vsearch=True,
        swarm=True,
        mothur=True,
        deblur=True,
    )
    sensitivity.sensitivity(tmp_path / "plan", folder, **opts)
    levels = list(tables.rows(tmp_path / "plan/workflows.tsv"))
    stress = {
        (r["workflow"], r["setting"], r["value"])
        for r in levels
        if r["tier"] == "candidate"
    }
    assert stress == {
        ("DADA2", "min_overlap", "20"),
        ("UNOISE", "assignment_identity", "1"),
        ("OTU", "minsize", "8"),
        ("mothur", "diffs", "0"),
        ("mothur", "diffs", "2"),
        ("mothur", "cutoff", "0.01"),
        ("Deblur", "trim_length", "90%-10"),
        ("Deblur", "min_reads", "1"),
    }
    shutil.copyfile(tmp_path / "plan/workflows.tsv", folder / "workflows.tsv")
    sensitivity.sensitivity(tmp_path / "frozen", folder, **opts)
    assert (tmp_path / "plan/design.tsv").read_bytes() == (
        tmp_path / "frozen/design.tsv"
    ).read_bytes()
    sensitivity.sensitivity(tmp_path / "base", folder, baseline_only=True, **opts)
    runs = list(tables.rows(tmp_path / "base/design.tsv"))
    assert len(runs) == 6
    assert all(r["role"] == "choice" and r["baseline"] == "True" for r in runs)
    assert not any(
        r["role"] == "stress" for r in tables.rows(tmp_path / "plan/design.tsv")
    )
    for r in runs:
        if r["workflow"] in ("OTU", "UNOISE"):
            values = {k: v[1] for k, v in json.loads(r["configuration"]).items()}
            assert [
                values[k]
                for k in (
                    "mapping_input",
                    "min_overlap",
                    "max_diffs",
                    "assignment_search",
                )
            ] == ["merged", "10", "10", "best"]


def test_batches_are_independent(tmp_path, monkeypatch):
    calls = []

    def fake(libs, *args):
        calls.append([r["Accession"] for r in libs])
        return {}, {}

    monkeypatch.setattr(workflows, "dada_batch", fake)
    workflows.dada(
        [dict(Accession=i, batch=i % 2) for i in range(4)], {}, {}, tmp_path, None
    )
    assert calls == [[0, 2], [1, 3]]


def test_mock_reference_denominators(tmp_path):
    (tmp_path / "mocks.tsv").write_text("sample\treference\nM\tmock.fa\n")
    (tmp_path / "mock.fa").write_text(">a\n" + "A" * 28 + "\n>b\n" + "T" * 22 + "\n")
    tables.write_rows(
        tmp_path / "native_counts.tsv",
        [
            dict(run="x", sample="M", feature=f, count=n)
            for f, n in [("A" * 20, 99), ("C" * 20, 1), ("Lost", 45)]
        ],
    )
    (row,) = diagnostics.mock_checks(
        tmp_path, tmp_path, [dict(dataset="D", run="x", workflow="A", role="choice")]
    )
    assert (
        row["unmatched_read_pct"] == 1
        and row["references_hit"] == 1
        and row["reference_coverage_pct"] == 50
    )


def test_deblur_forward_manifest_and_export(monkeypatch, tmp_path):
    calls = []

    def invoke(args, folder):
        calls.append(args)
        if args[0] == "biom":
            (folder / "sequences").mkdir()
            (folder / "sequences/dna-sequences.fasta").write_text(">x\nACGT\n")
            (folder / "counts.tsv").write_text(
                "# Constructed from biom file\n#OTU ID\tS1\tS0\nx\t2.0\t0.0\n"
            )

    monkeypatch.setattr(extra_workflows, "invoke", invoke)
    libs = [dict(Accession=s, Fastq1=str(tmp_path / (s + ".fq"))) for s in ("a", "b")]
    c, _ = extra_workflows.deblur(
        libs, dict(trim_length="120", min_reads="10"), dict(threads=1), tmp_path
    )
    assert c == {"a": {}, "b": {"ACGT": 2}}
    assert calls[1][1:3] == ["quality-filter", "q-score"]
    assert calls[2][1:3] == ["deblur", "denoise-16S"]
    assert "120" in calls[2] and "10" in calls[2]


def test_mothur_group_indices(tmp_path):
    p = tmp_path / "x"
    p.write_text(
        "#Compressed Format\n#2,S1\nRepresentative_Sequence\ttotal\tS1\nr\t4\t2,4\n"
    )
    assert extra_workflows.mothur_totals(p) == {"S1": 4}


@pytest.mark.skipif(not shutil.which("cutadapt"), reason="needs cutadapt")
def test_cutadapt_discards_untrimmed_pairs(tmp_path):
    src = tmp_path / "in"
    src.mkdir()
    (src / "primers.tsv").write_text("primer\nACGTACGT\nTTGGTTGG\n")
    for i, primer in enumerate(("ACGTACGT", "TTGGTTGG"), 1):
        with (src / f"S_R{i}.fastq").open("w") as f:
            for j in range(2):
                s = ("CCCCCCCC" if j and i == 2 else primer) + "A" * 80
                f.write(f"@{j}/{i}\n{s}\n+\n" + "I" * len(s) + "\n")
    (lib,) = preparation.trim(src, tmp_path, 1)
    assert lib["raw_fragments"] == 2
    (pair,) = reads.paired_records(lib["Fastq1"], lib["Fastq2"])
    assert all(r[1] == b"A" * 80 for r in pair)
    keep = tmp_path / "keep"
    keep.mkdir()
    (lib,) = preparation.trim(src, keep, 1, "keep:0.1")
    assert len(list(reads.paired_records(lib["Fastq1"], lib["Fastq2"]))) == 2


@pytest.mark.skipif(not shutil.which("vsearch"), reason="needs vsearch")
def test_recruitment_does_not_filter_twice(tmp_path):
    seq = "ACTGTAGCTACGACCTTGCAAAGTAGGAACACAGTCCGCTAGAGTCCGTGATCAGACTGACCGGTTACAATGTACG"
    f = tmp_path / "in.fq"
    f.write_text(
        "".join(
            f"@{i}\n{seq}\n+\n" + ("I" if i else "!") * len(seq) + "\n"
            for i in range(15)
        )
    )
    for mapping, n in [("raw", 15), ("filtered", 14)]:
        tmp = tmp_path / mapping
        tmp.mkdir()
        cfg = {
            k: v[0]
            for k, v in workflows.settings.levels_for("OTU", tmp_path, {}, False, [])[
                1
            ].items()
        }
        counts, stages = workflows.cluster(
            [dict(Accession="s", Fastq1=f, Fastq2="")],
            "OTU",
            dict(cfg, mapping_input=mapping),
            dict(threads=1),
            tmp,
            None,
        )
        assert stages["s"]["filtered"] == 14
        assert sum(counts["s"].values()) == n


def test_sra_mate_suffix_requires_same_spot(tmp_path):
    a, b = tmp_path / "a.fq", tmp_path / "b.fq"
    a.write_text("@SRR123.99.1\nAC\n+\nII\n")
    b.write_text("@SRR123.99.2\nTG\n+\nII\n")
    assert len(list(reads.paired_records(a, b))) == 1
    c = tmp_path / "c.fq"
    c.write_text("@SRR123.98.2\nTG\n+\nII\n")
    with pytest.raises(ValueError, match="Mate IDs"):
        list(reads.paired_records(a, c))


def test_same_reference_for_processing_and_split_sd():
    full = [
        {"s": {"a": 8, "b": 2, "rare": 1}},
        {"s": {"a": 2, "b": 8, "rare": 4, "z": 6}},
    ]
    halves = [
        [{"s": {"a": 4, "b": 1}}, {"s": {"a": 1, "b": 4, "rare": 2}}],
        [{"s": {"a": 1, "b": 4, "rare": 1}}, {"s": {"a": 4, "b": 1, "rare": 2}}],
    ]
    out = defaultdict(list)
    warnings = diagnostics.cells(
        "D",
        ["A", "B"],
        {"W": [0, 1]},
        [{"x": 1}, {"x": 2}],
        full,
        ["s"],
        halves,
        set(),
        out,
    )
    assert any("Fewer than 10" in w for w in warnings)
    assert [r["feature"] for r in out["cell_reference"]] == ["a", "b"]
    by = {r["feature"]: r for r in out["cell_variability"]}
    assert by["a"]["log2_sd"] == by["a"]["split_sd"] == by["a"]["sd_ratio"] == 1
    assert by["rare"]["split_sd"] == by["rare"]["sd_ratio"] == ""
    assert (by["z"]["count_min"], by["z"]["count_max"]) == (0, 6)
    assert (by["z"]["relative_min"], by["z"]["relative_max"]) == (0, 0.3)
    assert by["a"]["relative_max"] == pytest.approx(8 / 11)


def test_empty_split_intersection_preserves_only_full_spread():
    full = [{"s": {"a": 8, "b": 2}}, {"s": {"a": 2, "b": 8}}]
    halves = [[{"s": {"a": 4}}] * 2, [{"s": {"b": 4}}] * 2]
    out = defaultdict(list)
    warnings = diagnostics.cells(
        "D",
        ["A", "B"],
        {"W": [0, 1]},
        [{"x": 1}, {"x": 2}],
        full,
        ["s"],
        halves,
        set(),
        out,
    )
    assert any("No reference survived" in w for w in warnings)
    assert all(
        r["log2_sd"] == 1 and r["sd_ratio"] == "" for r in out["cell_variability"]
    )


def test_swarm_filters_seed_quality_and_cluster_support_before_tracing(
    tmp_path, monkeypatch
):
    # One high-quality seed copy rescues its cluster. Good members cannot rescue a bad seed.
    a, b, c, d, e, f = [
        "A" * 38 + suffix for suffix in ["AA", "CC", "GG", "TT", "AC", "CA"]
    ]
    records = {
        "x": [
            (a, "!"),
            (a, "I"),
            (b, "I"),
            (c, "I"),
            (c, "I"),
            (d, "!"),
            (d, "!"),
            (d, "!"),
            (e, "I"),
            (f, "I"),
        ],
        "y": [(b, "I")],
    }
    libs = []
    for s, rows in records.items():
        path = tmp_path / (s + ".fq")
        path.write_text(
            "".join(
                f"@{i}\n{seq}\n+\n{q * len(seq)}\n" for i, (seq, q) in enumerate(rows)
            )
        )
        libs.append(dict(Accession=s, Fastq1=path, Fastq2=""))

    def invoke(args, tmp):
        seqs = extra_workflows.fasta(tmp / "unique.fa")
        ids = {s: i for i, s in seqs.items()}
        groups = [(a, e), (b,), (c,), (d, f)]
        if args[0] == "swarm":
            (tmp / "clusters").write_text(
                "".join(" ".join(ids[s] for s in g) + "\n" for g in groups)
            )
        else:
            (tmp / "clean.fa").write_text(
                "".join(f">{ids[g[0]]}\n{g[0]}\n" for g in groups)
            )

    monkeypatch.setattr(extra_workflows, "invoke", invoke)
    trace = []
    counts, stages = extra_workflows.swarm(
        libs,
        dict(fastidious="on"),
        dict(threads=1),
        tmp_path,
        lambda *r: trace.append(r),
    )
    assert counts == {"x": {a: 3, b: 1}, "y": {b: 1}}
    assert stages["x"] == dict(nonchimeric=10, seed_quality=6, cluster_support=4)
    assert trace == [("x", 0, a), ("x", 1, a), ("x", 2, b), ("x", 8, a), ("y", 0, b)]


@pytest.mark.parametrize("method", ["consensus", "pooled", "per-sample"])
def test_dada_joint_chimeras_filter_counts_and_trace(tmp_path, monkeypatch, method):
    calls = []

    def fake(libs, cfg, opts, work, assign):
        assert cfg["chimera"] == "none"
        sample = libs[0]["Accession"]
        (work / "out").mkdir()
        tables.write_rows(
            work / "out/assignments.tsv",
            [
                dict(sample=sample, fragment=j, target=f)
                for j, f in enumerate(["keep", "drop"])
            ],
        )
        return {sample: {"keep": 1, "drop": 1}}, {
            sample: {"combined": 2, "retained": 2}
        }

    def invoke(args, tmp):
        calls.append(args)
        assert args[4] == method and args[6] == "default" and len(args[7:]) == 2
        assert args[3].index("mergeSequenceTables") < args[3].index(
            "removeBimeraDenovo"
        )
        rows = [dict(feature="keep", a=1, b=1)]
        if method == "per-sample":
            rows.append(dict(feature="drop", a=0, b=1))
        tables.write_rows(tmp / "retained.tsv", rows)

    monkeypatch.setattr(workflows, "dada_batch", fake)
    monkeypatch.setattr(workflows, "invoke", invoke)
    traced = []
    counts, stages = workflows.dada(
        [dict(Accession=s, batch=s) for s in "ab"],
        dict(chimera=method),
        dict(threads=1),
        tmp_path,
        lambda *r: traced.append(r),
    )
    expected = [("a", 0, "keep"), ("b", 0, "keep")]
    if method == "per-sample":
        expected.append(("b", 1, "drop"))
    assert len(calls) == 1 and traced == expected
    assert counts["a"] == {"keep": 1}
    assert counts["b"] == (
        {"keep": 1, "drop": 1} if method == "per-sample" else {"keep": 1}
    )
    for s in "ab":
        assert stages[s] == {"combined": 2, "retained": sum(counts[s].values())}


def test_deblur_main_and_import(tmp_path, monkeypatch):
    folder = tmp_path / "input"
    folder.mkdir()
    for k in (1, 2):
        (folder / f"S_R{k}.fq").write_text(
            f"@a/{k}\n" + "ACGT" * 30 + "\n+\n" + "I" * 120 + "\n"
        )
    from probe_sequencing import cleanup

    monkeypatch.setattr(cleanup, "preflight", lambda *args: None)
    monkeypatch.setattr(extra_workflows, "versions", lambda opts: {})
    monkeypatch.setattr(
        extra_workflows, "deblur", lambda *args: ({"S": {"A" * 80: 1}}, {"S": {}})
    )
    monkeypatch.setattr(sensitivity, "runtime", lambda *args: {})
    dest = tmp_path / "out"
    result = sensitivity.sensitivity(
        dest,
        folder,
        workflows=True,
        only=["Deblur"],
        amplicon_length=170,
        baseline_only=True,
    )
    assert result["summary"]["pipelines"] == 1
    assert (
        next(tables.rows(dest / "full_length_counts.tsv"))["count"]
        == "different length"
    )
    assert next(tables.rows(dest / "design.tsv"))["role"] == "choice"
    assert next(tables.rows(dest / "run_status.tsv"))["workflow"] == "Deblur"
    imported = tmp_path / "import"
    imported.mkdir()
    shutil.copyfile(dest / "design.tsv", imported / "design.tsv")
    shutil.copyfile(dest / "native_counts.tsv", imported / "counts.tsv")
    assert (
        sensitivity.sensitivity(tmp_path / "other", imported)["summary"]["pipelines"]
        == 1
    )
    forward = tmp_path / "forward"
    forward.mkdir()
    row = next(tables.rows(imported / "design.tsv"))
    cfg = json.loads(row["configuration"])
    cfg["input"] = ["Deblur", "forward"]
    tables.write_rows(
        forward / "design.tsv", [dict(row, configuration=json.dumps(cfg))]
    )
    shutil.copyfile(imported / "counts.tsv", forward / "counts.tsv")
    with pytest.raises(ValueError, match="forward-only"):
        sensitivity.sensitivity(tmp_path / "rejected", forward)


def test_sample_names_cannot_replace_matrix_columns(tmp_path):
    samples = ["feature", "dataset", "genus", "run", "sample:feature", "coast"]
    cells = [
        dict(dataset=d, feature="SR-123456789abc", sample=s,
             count_mean=i, count_sd=0, relative_mean=1, relative_sd=0)
        for d in ("D1", "D2") for i, s in enumerate(samples)
    ]
    diagnostics.write_matrices(tmp_path, {"cell_variability": cells})
    rows = list(tables.rows(tmp_path / "count_mean.tsv"))
    assert [r["dataset"] for r in rows] == ["D1", "D2"]
    assert rows[0]["feature"] == "SR-123456789abc"
    assert rows[0]["sample:feature"] == "4"
    assert rows[0]["coast"] == "5"
    assert list(rows[0].values())[2:] == list(map(str, range(len(samples))))
    assert "genus" not in rows[0]


def test_setting_contrasts_reused_only_for_matching_pipeline_sets(monkeypatch):
    configs = [dict(x=("W", i), y=("W", j)) for i in range(3) for j in range(2)][:-1]
    groups = {"W": list(range(5))}
    values = [{i: i + offset for i in range(n)} for n, offset in [(5, 0), (5, 2), (4, 5)]]
    expected = [diagnostics.breakdown(v, groups, configs) for v in values]
    calls = []
    basis = diagnostics.spread.joint_basis

    def record(grid):
        calls.append(len(grid))
        return basis(grid)

    monkeypatch.setattr(diagnostics.spread, "joint_basis", record)
    plan = diagnostics._grid_plan(configs)
    assert [diagnostics.breakdown(v, groups, configs, plan) for v in values] == expected
    assert calls == [5]  # The four-run subset is a complete 2 × 2 grid.
