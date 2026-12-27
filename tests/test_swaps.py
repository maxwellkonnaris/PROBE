import random
import shutil
from collections import Counter, defaultdict

import pytest

from probe_sequencing import sensitivity, swaps, tables

PAIR = ("UNOISE", "OTU")


def experiment(fn):
    results = {}
    for order, path in swaps.paths(*PAIR):
        assert path[0] == ("UNOISE",) * 4
        assert path[-1] == ("OTU",) * 4
        for a, b, step in zip(path, path[1:], order):
            assert [k for k, x, y in zip("ABCD", a, b) if x != y] == [step]
        for state in path:
            v = fn(*[int(w == "OTU") for w in state])
            results[state] = {
                "one": Counter(a=v, b=100 - v),
                "two": Counter(a=100 - v, b=v),
            }
    return list(swaps.compare(PAIR, results))


@pytest.mark.parametrize("index", range(4))
def test_only_one_block_changes(index):
    rows = experiment(lambda *v: 100 * v[index])
    changes = defaultdict(list)
    for kind, row in rows:
        if kind == "effect":
            value = 100 if row["step"] == "ABCD"[index] else 0
            assert row["ABCD_pct"] == row["DCBA_pct"] == row["average_pct"] == value
            assert row["note"] == ""
        else:
            changes[row["sample"], row["order"], row["feature"]].append(row)
    assert len(changes) == 8
    for path in changes.values():
        assert len(path) == 4
        assert sum(r["change"] for r in path) == path[-1]["after"] - path[0]["before"]


def test_interaction_threshold_and_zero_depth():
    for value in (5, 6):
        effects = [
            row
            for k, row in experiment(lambda a, b, c, d: value * a * d)
            if k == "effect"
        ]
        assert {r["step"] for r in effects if r["note"]} == (
            {"A", "D"} if value > 5 else set()
        )
    with pytest.raises(ValueError, match="No assigned reads"):
        swaps.project({"one": Counter(short=1)}, 0, 200)


def test_persisted_cache_checks_settings_and_files(tmp_path):
    jobs = []

    def build(path):
        jobs.append(path)
        (path / "file").write_text("original")

    def cached(option):
        return swaps.Cache(tmp_path, {"seed": 2}).block("A", [], option, build)

    first = cached("one")
    assert cached("one") == first
    assert cached("two") != first
    assert len(jobs) == 2
    (first / "data/file").write_text("changed")
    with pytest.raises(ValueError, match="verification failed"):
        cached("one")


@pytest.mark.skipif(not shutil.which("vsearch"), reason="needs VSEARCH")
def test_swaps_match_normal_counts_and_reuse_blocks(tmp_path):
    pytest.importorskip("numpy")
    src = tmp_path / "reads"
    src.mkdir()
    rng = random.Random(47)
    seqs = ["".join(rng.choices("ACGT", k=100)) for i in range(3)]
    for name, counts in [("library-A", (31, 17, 4)), ("library-B", (10, 21, 1))]:
        path = src / (name + ".fastq")
        path.write_text(
            "".join(
                f"@r{i}-{j}\n{seqs[i]}\n+\n{'I' * 100}\n"
                for i, n in enumerate(counts)
                for j in range(n)
            )
        )
    base = tmp_path / "normal"
    sensitivity.sensitivity(
        base, src, workflows=True, only=["UNOISE", "OTU"], baseline_only=True
    )
    out = tmp_path / "swaps"
    info = swaps.swaps(base, src, out)
    assert info["pairs"] == 1 and info["blocks_built"] > 0
    assert (
        swaps.swaps(base, src, tmp_path / "repeat", out / "cache")["blocks_built"] == 0
    )
    assert (out / "step_changes.tsv").read_bytes() == (
        tmp_path / "repeat/step_changes.tsv"
    ).read_bytes()
    runs = {r["workflow"]: r["run"] for r in tables.rows(base / "design.tsv")}
    normal = defaultdict(Counter)
    for r in tables.rows(base / "counts.tsv"):
        if r["feature"].startswith("SR-"):
            normal[r["run"], r["sample"]][r["feature"]] += int(r["count"])
    changes = defaultdict(list)
    for r in tables.rows(out / "step_changes.tsv"):
        changes[r["order"], r["sample"], r["feature"]].append(r)
    assert changes
    for (_, sample, f), rows in changes.items():
        left, right = (normal[runs[w], sample] for w in PAIR)
        assert float(rows[0]["before"]) == left[f] / sum(left.values())
        assert float(rows[-1]["after"]) == right[f] / sum(right.values())
        assert sum(float(r["change"]) for r in rows) == pytest.approx(
            float(rows[-1]["after"]) - float(rows[0]["before"])
        )
    effects = list(tables.rows(out / "step_effects.tsv"))
    assert len(effects) == 8
    assert all(float(r["average_pct"]) == 0 for r in effects if r["step"] in "AD")
    assert any(float(r["average_pct"]) > 0 for r in effects)
    mapped = defaultdict(Counter)
    for r in tables.rows(base / "merged_counts.tsv"):
        if r["feature"].startswith("SR-"):
            mapped[r["run"], r["sample"]][r["feature"]] += int(r["count"])
    for r in tables.rows(out / "merged_step_changes.tsv"):
        if r["position"] in ("1", "4"):
            side, key = (
                (PAIR[0], "before") if r["position"] == "1" else (PAIR[1], "after")
            )
            row = mapped[runs[side], r["sample"]]
            assert float(r[key]) == row[r["feature"]] / sum(row.values())
    assert list(tables.rows(out / "merged_step_effects.tsv"))
    assert (out / "merged_step_map.tsv").is_file()
    (src / "unexpected.txt").write_text("changed")
    with pytest.raises(ValueError, match="inputs do not match"):
        swaps.swaps(base, src, tmp_path / "mismatch")


def test_swarm_preparation_for_single_dada(tmp_path):
    path = tmp_path / "merged.fq"
    path.write_bytes(b"@1\nACGT\n+\nIIII\n@2\nACNT\n+\nIIII\n")
    result = swaps.unambiguous({"lib": path}, tmp_path)
    assert result["lib"].read_bytes() == b"@1\nACGT\n+\nIIII\n"


def test_rows_include_sequences_absent_from_one_sample():
    results = {
        state: {"first": Counter(a=1), "second": Counter(b=1)}
        for _, path in swaps.paths(*PAIR)
        for state in path
    }
    rows = [r for kind, r in swaps.compare(PAIR, results) if kind == "change"]
    assert len(rows) == 2 * 2 * 4 * 2
    assert all(
        r["before"] == r["after"] == 0
        for r in rows
        if r["sample"] == "first" and r["feature"] == "b"
    )


def test_unmeasurable_swarm_order_and_merged_read_flags(tmp_path):
    pair = ("DADA2", "Swarm")
    results = {}
    for _, path in swaps.paths(*pair):
        for state in path:
            n = 25 if state[1] == state[3] == "Swarm" else 0
            results[state] = {"sample": Counter(a=100 - n, b=n)}
    rows = list(swaps.compare(pair, results))
    effects = {r["step"]: r for kind, r in rows if kind == "effect"}
    d = effects["D"]
    assert d["ABCD_pct"] == 25 and d["DCBA_pct"] is None
    assert d["average_pct"] == d["lowest_pct"] == d["highest_pct"] == 25
    assert d["note"] == "DCBA cannot be measured in this order"
    tables.write_rows(tmp_path / "effects.tsv", effects.values())
    assert list(tables.rows(tmp_path / "effects.tsv"))[-1]["DCBA_pct"] == ""
    assert {s for s, r in effects.items() if r["ABCD_dada2_on_merged"]} == {"A", "B"}
    assert not any(r["DCBA_dada2_on_merged"] for r in effects.values())
    assert effects["B"]["lowest_dada2_on_merged"]
    assert not effects["B"]["highest_dada2_on_merged"]
    assert effects["B"]["average_dada2_on_merged"]
    for kind, r in rows:
        if kind == "change":
            assert r["before_dada2_on_merged"] == (
                r["order"] == "ABCD" and r["step"] == "B"
            )
            assert r["after_dada2_on_merged"] == (
                r["order"] == "ABCD" and r["step"] == "A"
            )
            assert (r["change"] is None) == (r["order"] == "DCBA" and r["step"] == "D")
    assert not any(
        v
        for _, r in swaps.compare(pair, results, paired=False)
        for k, v in r.items()
        if k.endswith("dada2_on_merged")
    )


@pytest.mark.skipif(not shutil.which("vsearch"), reason="needs VSEARCH")
def test_merged_swaps_preserve_depth_and_match_transient_sequences(tmp_path):
    rng = random.Random(90)
    seq = "".join(rng.choices("ACGT", k=100))
    close = seq[:42] + ("C" if seq[42] == "A" else "A") + seq[43:]
    tables.write_rows(
        tmp_path / "merged_map.tsv",
        [dict(feature="a", representative="a", main_reads=100)],
    )
    mapping = swaps.merged_lookup(tmp_path, {"a": seq, "b": close}, 1)
    assert mapping == {"a": "a", "b": "a"}
    pair = ("DADA2", "Swarm")
    states = {
        state: {
            "lib": Counter(a=75, b=25)
            if state[1] == state[3] == "Swarm"
            else Counter(a=100)
        }
        for _, path in swaps.paths(*pair)
        for state in path
    }
    assert swaps.write_comparisons(tmp_path, {pair: states}, True) == 16
    assert swaps.write_comparisons(tmp_path, {pair: states}, True, mapping) == 8
    effects = list(tables.rows(tmp_path / "merged_step_effects.tsv"))
    assert all(float(r["highest_pct"]) == 0 for r in effects)
    assert effects[-1]["DCBA_pct"] == ""
    assert effects[0]["ABCD_dada2_on_merged"] == "True"
    assert list(tables.rows(tmp_path / "step_effects.tsv"))[-1]["average_pct"] == "25.0"
    assert all(
        float(r["before"]) == float(r["after"]) == 1
        for r in tables.rows(tmp_path / "merged_step_changes.tsv")
    )


def test_clustering_effect_ranges_by_resolution(tmp_path):
    pair = ("DADA2", "OTU")
    states = {}
    for order, path in swaps.paths(*pair):
        offset = order.index("B") + 1
        moved, merged = (25, 14) if order == "ABCD" else (24, 15)
        # Only the adjacent states on either side of B matter for this check.
        for i, state in enumerate(path):
            row = Counter(a=100)
            if i == offset:
                row = Counter(a=100 - moved, similar=moved - merged, other=merged)
            states[state] = {"sample": row}
    for mapping, expected in [
        (None, (25, 24)),
        ({"a": "a", "similar": "a", "other": "other"}, (14, 15)),
    ]:
        swaps.write_comparisons(tmp_path, {pair: states}, True, mapping)
        file = "merged_step_effects.tsv" if mapping else "step_effects.tsv"
        b = next(r for r in tables.rows(tmp_path / file) if r["step"] == "B")
        assert [float(b[k]) for k in ("ABCD_pct", "DCBA_pct")] == pytest.approx(
            expected
        )
        assert [float(b[k]) for k in ("lowest_pct", "highest_pct")] == pytest.approx(
            sorted(expected)
        )
        assert (
            b["ABCD_dada2_on_merged"] == "True" and b["DCBA_dada2_on_merged"] == "False"
        )
