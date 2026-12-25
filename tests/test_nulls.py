from collections import Counter

import pytest

from probe_sequencing import aldex, example, nulls, reports, sensitivity, tables


@pytest.mark.parametrize("n,expected", [(4, 3), (5, 15), (6, 10), (7, 70), (8, 35)])
def test_distinct_balanced_partitions(n, expected):
    splits = nulls.splits(range(n), {}, 100, 42)
    assert len(splits) == expected
    assert (
        len(
            {
                frozenset(frozenset(s for s, a in x.items() if a == v) for v in "AB")
                for x in splits
            }
        )
        == expected
    )
    assert all(Counter(x.values()) == {"A": n // 2, "B": n // 2} for x in splits)
    assert splits[:2] == nulls.splits(range(n), {}, 2, 42)


def test_blocks_and_large_plans():
    blocks = dict(enumerate("aabbcde"))
    plans = nulls.splits(range(7), blocks, 100, 90)
    assert len(plans) == 6
    for p in plans:
        assert p[0] == p[1] and p[2] == p[3]
    with pytest.raises(ValueError, match="equal split"):
        nulls.splits(range(6), dict(enumerate("aabbcc")), 100, 1)
    assert len(nulls.splits(range(120), {}, 8, 9)) == 8


def test_saved_counts_reuse_and_failed_tests(tmp_path, monkeypatch, capsys):
    calls = []

    def fit(features, names, values, labels, case, control, pairs, draws, gamma, seed):
        calls.append((labels, draws, gamma, seed))
        if len(calls) == 2:
            raise ValueError("no fit")
        return (
            [dict(mean_log2_effect=1, p_adj_bh=0.01 if len(calls) == 1 else 1)],
            None,
            None,
        )

    monkeypatch.setattr(aldex, "runtime", lambda: {})
    monkeypatch.setattr(aldex, "compare", fit)
    source = tmp_path / "demo"
    example.demo(source)
    dest = tmp_path / "check"
    sensitivity.sensitivity(dest, source, null_splits=100)
    assert "80 ALDEx3 tests" in capsys.readouterr().err
    assert reports.verify(dest)
    rows = list(tables.rows(dest / "null_splits.tsv"))
    assert len(rows) == 8 and rows[0]["splits"] == "10"
    assert float(rows[0]["percent"]) == pytest.approx(100 / 9)
    assert rows[0]["failed_tests"] == "1"
    assert calls[:10] == calls[10:20]
    assert "Only 10 of 100" in (dest / "report.html").read_text(encoding="utf8")


def test_one_group_and_identical_table_cache(tmp_path, monkeypatch):
    from test_workflows import fixture

    src = tmp_path / "src"
    fixture(src)
    with pytest.raises(ValueError, match="--null-group"):
        sensitivity.sensitivity(tmp_path / "bad", src, null_splits=5)
    calls = []

    def fit(features, names, values, lookup, *args):
        calls.append((names, lookup, args))
        return [dict(mean_log2_effect=0, p_adj_bh=1)], None, None

    monkeypatch.setattr(aldex, "compare", fit)
    monkeypatch.setattr(aldex, "runtime", lambda: {})
    rows = list(tables.rows(src / "counts.tsv"))
    for r in rows:
        if r["feature"] == "X":
            r["count"] = "50"
    other = tmp_path / "other"
    other.mkdir()
    tables.write_rows(other / "counts.tsv", rows)
    tables.write_rows(other / "design.tsv", list(tables.rows(src / "design.tsv")))
    tables.write_rows(
        other / "groups.tsv",
        [dict(dataset="D", sample=i, group="A" if i < 4 else "B") for i in range(6)],
    )
    dest = tmp_path / "out"
    sensitivity.sensitivity(
        dest, other, null_splits=5, null_group="A", gamma=0.7, da_draws=35
    )
    assert (
        len(calls) == 3
        and calls[0][0] == list("0123")
        and calls[0][-1][-3:] == (35, 0.7, 42)
    )
    assert all(float(r["percent"]) == 0 for r in tables.rows(dest / "null_splits.tsv"))
    sensitivity.sensitivity(tmp_path / "again", dest, null_splits=5, null_group="A")
    assert calls[:3] == calls[3:]


def test_live_aldex_planted_and_identical():
    try:
        aldex.runtime()
    except ImportError:
        pytest.skip("Optional ALDEx3 runtime unavailable")
    samples = [str(i) for i in range(16)]
    split = nulls.splits(samples, {}, 1, 42)[0]
    design, status, matrices = [], [], {}
    for run in ["planted", "identical"]:
        design.append(dict(dataset="Test", run=run, role="choice"))
        status.append(dict(run=run, status="finished"))
        x = {s: {f"f{j}": 1000 for j in range(20)} for s in samples}
        if run == "planted":
            for s in samples:
                x[s]["f0"] = 100000 if split[s] == "A" else 10
        matrices[run] = {"final": x}
    results = nulls.evaluate(
        design,
        status,
        matrices,
        {},
        [],
        dict(seed=42, da_draws=128, gamma=0.5, null_splits=1),
    )
    assert [r["percent"] for r in results["null_splits"]] == [100, 0]


def test_parallel_split_order_and_partial_reuse(monkeypatch, capsys):
    from threading import Barrier, get_ident

    barrier = Barrier(2)
    threads = set()
    calls = []

    def fit(features, names, values, labels, *args):
        if get_ident() not in threads:
            threads.add(get_ident())
            barrier.wait(timeout=10)
        calls.append((names, labels))
        return (
            [dict(mean_log2_effect=1, p_adj_bh=0.01 if max(values[0]) > 10 else 1)],
            {},
            [],
        )

    monkeypatch.setattr(aldex, "compare", fit)
    runs = [dict(run=i, dataset="d", role="choice") for i in range(3)]
    status = [dict(run=i, status="finished") for i in range(3)]
    matrices = {
        i: {
            "final": {
                s: {"a": 11 if i == 1 and s == 0 else 10, "b": 25} for s in range(5)
            }
        }
        for i in range(3)
    }
    result = nulls.evaluate(
        runs,
        status,
        matrices,
        {},
        [],
        dict(null_splits=15, seed=40, da_draws=16, gamma=0.5, threads=2),
    )
    assert len(threads) == 2 and len(calls) == 27
    assert [r["splits_with_a_finding"] for r in result["null_splits"]] == [0, 12, 0]
    assert "Estimated total time" in capsys.readouterr().err
    assert "0% does not show that a pipeline can detect real differences." in nulls.NOTE


def test_live_session_matches_every_standalone_result(monkeypatch):
    try:
        aldex.runtime()
    except ImportError:
        pytest.skip("Optional ALDEx3 runtime unavailable")
    plan = nulls.splits(list("abcdefghi"), {}, 3, 91)

    def fit(labels):
        names = list(labels)
        data = [[100 + ord(s) * i for s in names] for i in range(8)]
        data[0] = [100000 if plan[0].get(s) == "A" else 1 for s in names]
        return aldex.compare(
            list("abcdefgh"), names, data, labels, "A", "B", None, 64, 0.25, 91
        )[0]

    expected = [fit(labels) for labels in plan]
    assert any(r["p_adj_bh"] < 0.05 for r in expected[0])
    processes = []
    popen = nulls.subprocess.Popen

    def track(*args, **kwargs):
        processes.append(args[0])
        return popen(*args, **kwargs)

    monkeypatch.setattr(nulls.subprocess, "Popen", track)
    with nulls.session():
        assert [fit(labels) for labels in plan] == expected
    assert len(processes) == 1
    assert aldex.split_runner.get() is None
