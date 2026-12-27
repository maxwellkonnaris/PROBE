"""A second, abundance-ordered view of features on the shared sequence window."""

from collections import Counter, defaultdict
from pathlib import Path
from shutil import which
from tempfile import TemporaryDirectory

from . import spread, study, tables, workflows


def cluster(sequences, abundance, threads, peak=None):
    """Freeze centroids on main runs, then assign controls against the same panel."""
    peak = abundance if peak is None else peak
    eligible = {f for f in abundance if peak[f] >= 2}
    if not eligible:
        return {f: f for f in sequences}
    main = sorted(eligible, key=lambda f: (-abundance[f], sequences[f], f))
    labels = main + sorted(sequences.keys() - eligible)
    with TemporaryDirectory() as temp:
        root = Path(temp)
        for name, features in (("main", main), ("all", labels)):
            with (root / (name + ".fa")).open("w") as out:
                for i, f in enumerate(features):
                    out.write(f">{i}\n{sequences[f]}\n")
        args = [
            "--id",
            "0.97",
            "--iddef",
            1,
            "--strand",
            "plus",
            "--qmask",
            "none",
            "--minseqlength",
            1,
            "--minwordmatches",
            1,
            "--maxaccepts",
            0,
            "--maxrejects",
            0,
            "--threads",
            threads,
            "--quiet",
        ]
        workflows.invoke(
            [
                "vsearch",
                "--cluster_smallmem",
                "main.fa",
                "--usersort",
                "--centroids",
                "centroids.fa",
                *args,
            ],
            root,
        )
        workflows.invoke(
            [
                "vsearch",
                "--usearch_global",
                "all.fa",
                "--db",
                "centroids.fa",
                "--dbmask",
                "none",
                "--maxhits",
                1,
                "--uc",
                "hits.uc",
                *args,
            ],
            root,
        )
        result = {}
        with (root / "hits.uc").open() as stream:
            for line in stream:
                fields = line.rstrip().split("\t")
                if fields[0] == "H":
                    result[labels[int(fields[8])]] = main[int(fields[9])]
        if eligible - result.keys():
            raise ValueError(
                "A main feature had no 97% centroid. Check the shared sequence window."
            )
        # A rare or split-only sequence without a match retains its own counts.
        return {f: result.get(f, f) for f in labels}


def merged(
    folder,
    root,
    design,
    matrices,
    blocks,
    opts,
    sections,
    depth_only,
    views=None,
    native=None,
):
    from . import presence, sensitivity, stability, uncertainty

    out = defaultdict(list)
    warnings = []
    sequences = defaultdict(dict)
    for r in sections["shared_regions"]:
        sequences[r["dataset"]][r["feature"]] = r["sequence"]
    for r in sensitivity.records(
        folder, "shared_regions.tsv", "dataset feature sequence"
    ):
        seq = r["sequence"].upper()
        if sequences[r["dataset"]].setdefault(r["feature"], seq) != seq:
            raise ValueError("Conflicting shared-region sequences for " + r["feature"])
    projected = {}
    eligible = []
    finished = {r["run"] for r in sections["run_status"] if r["status"] == "finished"}
    for d, runs in study.main_runs(design, sections["run_status"]).items():
        if d in depth_only:
            continue
        rows = [
            r
            for r in design
            if r["dataset"] == d
            and r["role"] in ("choice", "matched", "half1", "half2")
        ]
        totals = {}
        abundance = Counter()
        peak = Counter()
        for r in rows:
            run = r["run"]
            if run not in finished:
                continue
            total = Counter()
            for counts in matrices[run]["final"].values():
                total.update(
                    {f: n for f, n in counts.items() if n and f not in spread.RESERVED}
                )
            totals[run] = total
            if r["role"] == "choice":
                abundance.update(total)
                peak |= total
        seqs = {
            f: sequences[d].get(f, f).upper()
            for total in totals.values()
            for f in total
        }
        if len({len(s) for s in seqs.values()}) != 1 or any(
            len(s) < 34 or set(s) - set("ACGT") for s in seqs.values()
        ):
            continue
        if not which("vsearch"):
            warnings.append(
                f"{d} · Install VSEARCH for the 97% merged comparison. Exact results are available."
            )
            continue
        mapping = cluster(seqs, abundance, opts["threads"], peak)
        eligible.extend(rows)
        for f, rep in mapping.items():
            out["merged_map"].append(
                dict(
                    dataset=d,
                    feature=f,
                    representative=rep,
                    main_reads=abundance[f],
                    max_pipeline_reads=peak[f],
                )
            )
        for run, total in totals.items():
            cols = {}
            for s, counts in matrices[run]["final"].items():
                x = Counter()
                for f, n in counts.items():
                    x[mapping.get(f, f)] += n
                cols[s] = x
            projected[run] = {"final": cols}
        for row in runs:
            run = row["run"]
            present = totals[run]
            targets = {
                mapping[f]: f for f in sorted(present, key=lambda f: (present[f], f))
            }
            for f in sorted(abundance.keys() - present.keys()):
                target = targets.get(mapping[f])
                out["merged_missing"].append(
                    dict(
                        dataset=d,
                        feature=f,
                        run=run,
                        workflow=row["workflow"],
                        status=f"merged into {target}" if target else "not found",
                    )
                )
    if not eligible:
        return {}, warnings
    ids = {r["run"] for r in eligible}
    status = [r for r in sections["run_status"] if r["run"] in ids]
    tables.write_rows(root / "merged_counts.tsv", sensitivity.long_rows(projected))
    data = dict(run_status=status, design=eligible)
    if opts["case"]:
        data.update(
            stability.compare(
                folder,
                eligible,
                projected,
                blocks,
                opts["case"],
                opts["control"],
                opts["seed"],
                opts["da_draws"],
                opts["gamma"],
                include_halves=True,
                estimates_path=root / "merged_effect_estimates.tsv",
                excluded={
                    (r["dataset"], r["sample"])
                    for r in sections.get("comparison_exclusions", [])
                    if r["excluded"] == "sample"
                },
            )
        )
        for key in ("pipeline_effects", "conclusions", "conclusion_runs"):
            out["merged_" + key] = data[key]
    extra, notes = workflows.compare(
        folder, eligible, projected, blocks, opts, data, set()
    )
    for key in (
        "cell_variability",
        "sample_depth",
        "workflow_shares",
        "standard_splits",
        "workflow_distances",
        "effect_points",
        "workflow_omissions",
        "taxon_profiles",
        "finding_stability",
        "grid",
    ):
        out["merged_" + key] = extra.get(key, [])
    presence.write(
        folder,
        root,
        eligible,
        projected,
        {**sections, **out},
        set(),
        "merged_",
        native=native,
    )
    if views is not None:
        views["merged"] = uncertainty.build(
            root, eligible, projected, status, set(), "merged_"
        )
    out["merged_taxon_sources"] = list(
        study.sources(eligible, status, projected, blocks, set())
    )
    out["merged_headlines"] = list(
        study.overview(out["merged_taxon_sources"], clustered=True)
    )
    warnings.extend("Merged 97% · " + w for w in notes if "Split controls" not in w)
    return dict(out), warnings
