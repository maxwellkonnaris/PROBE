import json

from probe_sequencing import aldex, sensitivity, tables


def study(tmp_path):
    folder = tmp_path / "reads"
    folder.mkdir()
    design, counts = [], []
    for i, n in enumerate([100, 110, 60, 50]):
        w = "A" if i < 2 else "B"
        run = w + str(i)
        design.append(
            dict(
                run=run,
                dataset="D",
                workflow=w,
                role="choice",
                reason="fixture",
                configuration=json.dumps({"cut": [w, str(i)]}),
            )
        )
        for s in range(4):
            counts.append(
                dict(run=run, sample=str(s), feature="x", count=n if s == 0 else n * 10)
            )
            counts.append(
                dict(
                    run=run, sample=str(s), feature="y", count=200 - n if s == 0 else 0
                )
            )
            counts.append(
                dict(run=run, sample=str(s), feature="z", count=int(i != 3 and s == 2))
            )
    tables.write_rows(folder / "design.tsv", design)
    tables.write_rows(folder / "counts.tsv", counts)
    return folder


def test_variance_parts_and_depth(tmp_path):
    dest = tmp_path / "out"
    sensitivity.sensitivity(dest, study(tmp_path))
    by = {
        (r["sample"], r["feature"]): r
        for r in tables.rows(dest / "cell_variability.tsv")
    }
    x = by["0", "x"]
    assert [
        float(x[k])
        for k in (
            "count_mean",
            "count_within_variance",
            "count_between_variance",
            "count_variance",
        )
    ] == [80, 25, 625, 650]
    assert float(by["1", "x"]["count_mean"]) == 800
    assert float(by["2", "z"]["detection_fraction"]) == 0.75
    assert by["0", "z"]["detection_state"] == "not detected"
    for row in by.values():
        for field in ["count", "relative", "detection"]:
            assert float(row[field + "_variance"]) == float(
                row[field + "_within_variance"]
            ) + float(row[field + "_between_variance"])
    depth = list(tables.rows(dest / "pipeline_depth.tsv"))
    assert len(depth) == 16
    assert {float(r["sampling_depth"]) for r in depth if r["sample"] == "0"} == {200}
    assert {r["status"] for r in tables.rows(dest / "finding_stability.tsv")} == {
        "not run"
    }


def test_findings_denominators_and_states(tmp_path, monkeypatch):
    folder = study(tmp_path)
    tables.write_rows(
        folder / "groups.tsv",
        [
            dict(dataset="D", sample=str(i), group="a" if i < 2 else "b")
            for i in range(4)
        ],
    )
    monkeypatch.setattr(aldex, "runtime", lambda: "test")

    def fit(features, names, values, *args):
        n = values[features.index("x")][0]
        if n == 110:
            raise ValueError("unavailable test")
        return (
            [
                dict(
                    feature=f,
                    mean_log2_effect=-1 if n == 50 else 1,
                    p_adj_bh=0.2 if n == 60 else 0.01,
                )
                for f in features
            ],
            {},
            [],
        )

    monkeypatch.setattr(aldex, "compare", fit)
    dest = tmp_path / "out"
    sensitivity.sensitivity(dest, folder, case="a", control="b")
    rows = {r["feature"]: r for r in tables.rows(dest / "finding_stability.tsv")}
    presence = {
        r["feature"]: r["finding"] for r in tables.rows(dest / "feature_presence.tsv")
    }
    assert presence["x"] == "Direction reverses"
    assert rows["x"]["same_direction_fraction"] == "0.5"
    assert rows["x"]["significant_fraction"] == "0.5"
    assert float(rows["x"]["significant_among_tested"]) == 2 / 3
    assert rows["z"]["not_detected"] == rows["z"]["unavailable"] == "1"
    states = {
        r["run"]: r["finding_state"]
        for r in tables.rows(dest / "taxon_profiles.tsv")
        if r["feature"] == "z"
    }
    assert states == {
        "A0": "significant",
        "A1": "can't be compared",
        "B2": "not significant",
        "B3": "not detected",
    }
