from collections import Counter

import pytest

from probe_sequencing import (
    cleanup,
    cli,
    merge_order,
    pipelines,
    reports,
    sensitivity,
    tables,
    workflows,
)


def test_isolated_merge_diagnostic(tmp_path, monkeypatch):
    folder = tmp_path / "inputs"
    folder.mkdir()
    for sample in ("yellow", "blue"):
        for mate in (1, 2):
            (folder / f"{sample}_R{mate}.fq").write_text(
                "".join(
                    f"@r{i}/{mate}\n" + "A" * 140 + "\n+\n" + "I" * 140 + "\n"
                    for i in range(10)
                )
            )
    monkeypatch.setattr(cleanup, "preflight", lambda *a: [])
    monkeypatch.setattr(sensitivity, "runtime", lambda *a: {})

    def native(w, libs, cfg, opts, tmp, assign):
        result = {}
        for lib in libs:
            sample = lib["Accession"]
            result[sample] = Counter({"A" * 140: 8, "C" * 140: 2})
            for i in range(10):
                assign(sample, i, ("A" if i < 8 else "C") * 140)
        return result, {s: {} for s in result}

    monkeypatch.setattr(workflows, "native", native)
    main = tmp_path / "main"
    sensitivity.sensitivity(
        main,
        folder,
        workflows=True,
        only=["DADA2"],
        amplicon_length=140,
        baseline_only=True,
    )
    before = pipelines.inventory({"main": main})

    def early(tmp, inputs, cfg, opts):
        assert cfg["truncation"] == "130:130"
        return {"yellow": Counter({"A" * 140: 6, "C" * 140: 4}), "blue": Counter()}

    monkeypatch.setattr(merge_order, "early_merge", early)
    dest = tmp_path / "merge"
    assert (
        cli.main(["merge-order", str(main), "--inputs", str(folder), "-o", str(dest)])
        == 0
    )
    rows = {r["sample"]: r for r in tables.rows(dest / "merge_order.tsv")}
    assert float(rows["yellow"]["change_pct"]) == pytest.approx(20)
    assert (
        rows["blue"]["status"] == "can't be compared"
        and rows["blue"]["change_pct"] == ""
    )
    assert (dest / "COMPLETE").is_file()
    assert {
        int(r["difference"])
        for r in tables.rows(dest / "merge_order_counts.tsv")
        if r["sample"] == "yellow"
    } == {2, -2}
    for parent in [folder, main]:
        with pytest.raises(ValueError, match="outside"):
            merge_order.compare(main, folder, parent / "nested")
    (folder / "changed.txt").write_text("unverified")
    with pytest.raises(ValueError, match="do not match"):
        merge_order.compare(main, folder, tmp_path / "other")
    assert before == pipelines.inventory({"main": main})
    reports.verify(main)
