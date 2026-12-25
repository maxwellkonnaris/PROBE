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
        if r["tier"] == "stress"
    }
    assert stress == {
        ("OTU", "singletons", "keep"),
        ("UNOISE", "max_ee", "2"),
        ("OTU", "max_ee", "2"),
        ("DADA2", "truncation", "0:0"),
        ("DADA2", "omega_a", "1e-20"),
        ("DADA2", "detect_singletons", "on"),
        ("Deblur", "min_reads", "1"),
    }
    shutil.copyfile(tmp_path / "plan/workflows.tsv", folder / "workflows.tsv")
    sensitivity.sensitivity(tmp_path / "frozen", folder, **opts)
    assert (tmp_path / "plan/design.tsv").read_bytes() == (
        tmp_path / "frozen/design.tsv"
    ).read_bytes()
    sensitivity.sensitivity(tmp_path / "base", folder, baseline_only=True, **opts)
    runs = list(tables.rows(tmp_path / "base/design.tsv"))
    assert len(runs) == 6 and all(r["role"] == "choice" for r in runs)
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
        cfg = {k: v[0][0] for k, v in workflows.defaults(False)["OTU"].items()}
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
