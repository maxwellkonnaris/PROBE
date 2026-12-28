"""Finite-grid, sample-specific diagnostics. No fitted pipeline distribution."""

import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from functools import lru_cache
from statistics import median

from . import spread, tables


def _grid_plan(configs):
    """Reuse the same setting contrasts for cells detected by the same runs."""
    # Large grids can have quadratic contrast matrices. Limit retained plans.
    capacity = min(64, 1024**2 // max(1, len(configs)**2))

    @lru_cache(maxsize=capacity)
    def plan(indices):
        grid = [configs[i] for i in indices]
        complete = spread.grid_size(grid) == len(grid)
        return grid, complete, None if complete else spread.joint_basis(grid)

    return plan


def breakdown(values, groups, configs, plan=None):
    """Return unconditional contributions over workflows represented by positive observations."""
    import numpy as np

    plan = plan or _grid_plan(configs)
    means = []
    terms = []
    for workflow, indices in groups.items():
        idx = [i for i in indices if i in values]
        if not idx:
            continue
        x = np.array([values[i] for i in idx], dtype=float)
        means.append(x[0] if x.min() == x.max() else x.mean())
        if len(idx) == 1:
            continue
        x -= means[-1]
        grid, complete, basis = plan(tuple(idx))
        total = float(x @ x / len(idx))
        effects = Counter()
        if complete:
            for k in grid[0]:
                sums, counts = Counter(), Counter()
                for c, v in zip(grid, x):
                    sums[c[k]] += v
                    counts[c[k]] += 1
                if len(sums) > 1:
                    effects[k] = sum(
                        v * v / counts[lvl] for lvl, v in sums.items()
                    ) / len(idx)
            rest = "Interactions"
        else:
            rest = "Unresolved" if basis is None else "Residual"
            if basis is not None:
                b, pool, labels, _ = basis
                for (k, _), v in zip(labels, ((x @ b) ** 2) @ pool / len(idx)):
                    effects[k] += float(v)
        terms.extend((workflow, k, v) for k, v in effects.items())
        terms.append((workflow, rest, max(0, total - sum(effects.values()))))
    if not means:
        return []
    return [
        (
            "All",
            "Between workflows",
            float(np.var(means)) if min(means) != max(means) else 0.0,
        )
    ] + [(w, k, v / len(means)) for w, k, v in terms]


def sample_columns(samples):
    """Disambiguate metadata names without renaming ordinary sample columns."""
    used = {"dataset", "feature", "genus", "run"}
    original = set(samples)
    for sample in samples:
        name = sample.strip()
        while name in used or (name != sample and name in original):
            name = "sample:" + name
        used.add(name)
        yield name


def write_matrices(root, sections):
    """Pivot the saved cell statistics without estimating anything again."""
    for prefix in ("", "merged_"):
        cells = sections.get(prefix + "cell_variability", [])
        if not cells:
            continue
        matrix = defaultdict(dict)
        samples = {}
        datasets = set()
        for cell in cells:
            dataset, sample = cell["dataset"], cell["sample"]
            datasets.add(dataset)
            samples[sample] = None
            matrix[dataset, cell["feature"]][sample] = cell
        keys = ["dataset", "feature"] if len(datasets) > 1 else ["feature"]
        for field in ("count_mean", "count_sd", "relative_mean", "relative_sd"):
            with tables.output(root / f"{prefix}{field}.tsv") as stream:
                writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                writer.writerow([*keys, *sample_columns(samples)])
                for key, by_sample in matrix.items():
                    writer.writerow(
                        [
                            *key[-len(keys) :],
                            *(by_sample.get(s, {}).get(field, "") for s in samples),
                        ]
                    )


def moments(values, groups, prefix):
    """Population moments for a uniform workflow, then a uniform pipeline in it."""

    means, variances = {}, []
    for name, indices in groups.items():
        xs = [values[i] for i in indices]
        mu = means[name] = spread.stable_mean(xs)
        variances.append(math.fsum((x - mu) ** 2 for x in xs) / len(xs))
    mean = spread.stable_mean(list(means.values()))
    between = math.fsum((x - mean) ** 2 for x in means.values()) / len(means)
    within = spread.stable_mean(variances)
    variance = between + within
    sd = math.sqrt(variance)
    return {
        prefix + "_mean": mean,
        prefix + "_variance": variance,
        prefix + "_within_variance": within,
        prefix + "_between_variance": between,
        prefix + "_sd": sd,
        prefix + "_sd_over_mean": sd / mean if mean else "",
        prefix + "_workflow_pct": 100 * between / variance if variance else "",
        prefix + "_settings_pct": 100 * within / variance if variance else "",
        prefix + "_workflow_means": json.dumps(means, separators=(",", ":")),
    }


def sample_depth(dataset, sample, full, groups):
    depths = [sum(run[sample].values()) for run in full]
    stats = moments(depths, groups, "depth")
    return dict(
        dataset=dataset,
        sample=sample,
        **stats,
        depth_min=min(depths),
        depth_max=max(depths),
    )


def cells(
    dataset,
    ids,
    groups,
    configs,
    full,
    names,
    halves,
    unsupported,
    out,
    standard_only=False,
):
    """Separate detection and positive log ratios on a fixed per-sample reference."""
    plan = _grid_plan(configs)
    represented = [
        {f for row in a.values() for f, n in row.items() if n > 0} for a in full
    ]
    owner = {i: w for w, idx in groups.items() for i in idx}
    features = sorted(set().union(*represented))
    coverage = Counter(f for fs in represented for f in fs)
    warnings = []
    small, no_split = [], []
    for sample in names:
        rows = [a[sample] for a in full]
        depths = [sum(row.values()) for row in rows]
        common = set.intersection(
            *({f for f, n in row.items() if n > 0} for row in rows)
        )
        if len(halves) == 2:
            shared = common.copy()
            for half in halves:
                for i, counts in enumerate(half):
                    if owner[i] not in unsupported:
                        shared.intersection_update(
                            f for f in common if counts[sample].get(f, 0) > 0
                        )
            if shared:
                common = shared
            elif common:
                no_split.append(sample)
        common = sorted(common)
        if len(common) < 10:
            small.append(sample)
        for f in common:
            out["cell_reference"].append(
                dict(dataset=dataset, sample=sample, feature=f)
            )

        def center(row):
            if not common or not all(row.get(f, 0) > 0 for f in common):
                return None
            return math.fsum(math.log2(row[f]) for f in common) / len(common)

        centers = [center(row) for row in rows]
        hcenters = [[center(a[sample]) for a in half] for half in halves]
        for f in features:
            counts = [row.get(f, 0) for row in rows]
            relative = [n / depth for n, depth in zip(counts, depths) if depth]
            positive = [i for i, n in enumerate(counts) if n > 0]
            unknown = len(ids) - coverage[f]
            # With only one reference, its ratio to itself would be a false zero.
            ratios = {
                i: math.log2(rows[i][f]) - centers[i]
                for i in positive
                if common and not (len(common) == 1 and f == common[0])
            }
            values = list(ratios.values())
            key = dict(dataset=dataset, sample=sample, feature=f)
            terms = breakdown(ratios, groups, configs, plan) if len(values) > 1 else []
            total = sum(v for _, _, v in terms)
            for w, k, v in terms:
                out["cell_components"].append(
                    dict(
                        **key,
                        workflow=w,
                        source=k,
                        variance=v,
                        share_pct=100 * v / total if total else "",
                    )
                )
            squared = defaultdict(list)
            for i in ratios:
                if len(halves) != 2 or owner[i] in unsupported:
                    continue
                a, b = (half[i][sample].get(f, 0) for half in halves)
                if a and b and all(h[i] is not None for h in hcenters):
                    delta = (math.log2(a) - hcenters[0][i]) - (
                        math.log2(b) - hcenters[1][i]
                    )
                    squared[owner[i]].append((delta / 2) ** 2)
            nsplit = len(squared) if standard_only else sum(map(len, squared.values()))
            sampling = (
                math.sqrt(sum(sum(a) / len(a) for a in squared.values()) / len(squared))
                if squared and sum(map(len, squared.values())) == len(values)
                else ""
            )
            sd = math.sqrt(total) if terms else ""
            mid = median(values) if values else None
            out["cell_variability"].append(
                dict(
                    **key,
                    finished=len(ids),
                    detected=len(positive),
                    detection_fraction=len(positive) / len(ids),
                    detection_state="detected" if positive else "not detected",
                    **moments([int(n > 0) for n in counts], groups, "detection"),
                    pair_agreement=1
                    - 2
                    * len(positive)
                    * (len(ids) - len(positive))
                    / (len(ids) * (len(ids) - 1))
                    if len(ids) > 1
                    else "",
                    observed_zero=len(ids) - unknown - len(positive),
                    not_represented=unknown,
                    count_min=min(counts),
                    count_max=max(counts),
                    relative_min=min(relative, default=""),
                    relative_max=max(relative, default=""),
                    reference_size=len(common),
                    log2_sd=sd,
                    log2_min=min(values, default=""),
                    log2_max=max(values, default=""),
                    log2_mad=median(abs(v - mid) for v in values)
                    if len(values) > 1
                    else "",
                    usable_splits=nsplit,
                    split_sd=sampling,
                    sd_ratio=sd / sampling if sd != "" and sampling else "",
                    **moments(counts, groups, "count"),
                    **moments(relative, groups, "relative"),
                )
            )

    if small:
        warnings.append(
            f"{dataset} · Fewer than 10 reference features in {len(small)} of {len(names)} samples "
            f"({', '.join(small[:5])}{', …' if len(small) > 5 else ''}). "
            "Including a feature in its own small reference can shrink its log-ratio SD. "
            "Check count and relative-abundance ranges. An empty reference gives no SD."
        )
    if no_split:
        warnings.append(
            f"{dataset} · No reference survived both halves for {len(no_split)} samples. "
            "Only full-run spread is available for those samples."
        )
    return warnings


def matching(dataset, ids, full, out, sequences):
    """Count overlap on the reported coordinates and a shared ungapped 97% panel."""
    profiles = []
    for samples in full:
        row = Counter()
        for x in samples.values():
            row.update(x)
        profiles.append(row)

    def audit(level, profiles):
        shared = set.intersection(*(set(c) for c in profiles))
        for run, c in zip(ids, profiles):
            total = sum(c.values())
            overlap = sum(c[k] for k in shared)
            out["matching_audit"].append(
                dict(
                    dataset=dataset,
                    run=run,
                    level=level,
                    features=len(c),
                    shared_features=len(shared),
                    reads=total,
                    shared_reads=overlap,
                    shared_pct=100 * overlap / total if total else "",
                )
            )

    audit(
        "genus"
        if dataset.endswith(" · genus")
        else "exact shared window"
        if sequences
        else "supplied features",
        profiles,
    )
    if not sequences:
        return
    # A fixed union of observed main features. No transitive chaining.
    reps, lookup = {}, {}
    index = defaultdict(list)
    for f in sorted(
        set().union(*(set(c) for c in profiles)), key=lambda f: (sequences[f], f)
    ):
        seq = sequences[f]
        threshold = len(seq) * 3 // 100
        best = (threshold + 1, "")
        # A sequence within k mismatches shares at least one of k+1 exact blocks.
        keys = [(i, seq[i :: threshold + 1]) for i in range(threshold + 1)]
        for label in sorted({label for key in keys for label in index[key]}):
            ref = reps[label]
            distance = 0
            for a, b in zip(seq, ref):
                distance += a != b
                if distance > best[0]:
                    break
            best = min(best, (distance, label))
        if best[0] > threshold:
            reps[f] = seq
            for key in keys:
                index[key].append(f)
            best = (0, f)
        lookup[f] = best[1]
        out["matching_map"].append(
            dict(dataset=dataset, feature=f, representative=best[1], mismatches=best[0])
        )
    mapped = []
    for c in profiles:
        row = Counter()
        for f, n in c.items():
            row[lookup[f]] += n
        mapped.append(row)
    audit("97% shared window, ungapped", mapped)


def findings(dataset, ids, sections, out):
    lookup = {r["run"]: r for r in sections.get("design", [])}
    if not lookup:
        return
    results = defaultdict(list)
    selected = set(ids)
    for row in sections.get("pipeline_effects", []):
        if row["dataset"] == dataset and row["run"] in selected:
            results[row["feature"]].append(row)
    for f, records in sorted(results.items()):
        valid = sorted(
            (r["mean_log2_effect"], r["run"], r["p_adj_bh"])
            for r in records
            if r["mean_log2_effect"] != "" and r["p_adj_bh"] != ""
        )
        if not valid:
            continue
        out["effect_bounds"].append(
            dict(
                dataset=dataset,
                feature=f,
                finished=len(ids),
                tested=len(valid),
                low=valid[0][0],
                high=valid[-1][0],
                low_run=valid[0][1],
                high_run=valid[-1][1],
            )
        )
        for i, (value, run, q) in enumerate(valid, 1):
            out["specifications"].append(
                dict(
                    dataset=dataset,
                    feature=f,
                    rank=i,
                    run=run,
                    workflow=lookup[run]["workflow"],
                    log2_effect=value,
                    p_adj_bh=q,
                )
            )


def fingerprints(design, matrices):
    for r in design:
        final = matrices.get(r["run"], {}).get("final", {})
        if not final:
            continue
        h = hashlib.sha256()
        for sample, x in sorted(final.items()):
            for f, n in sorted(x.items()):
                if n:
                    h.update(f"{sample}\t{f}\t{n:.17g}\n".encode())
        yield dict(
            dataset=r["dataset"], run=r["run"], role=r["role"], sha256=h.hexdigest()
        )


def mock_checks(folder, root, design):
    """Exact occurrence in the supplied strands, as in the DADA2 tutorial."""
    manifest = folder / "mocks.tsv"
    if not manifest.is_file():
        return []
    references = {}
    for r in tables.rows(manifest, ["sample", "reference"]):
        path = (folder / r["reference"]).resolve()
        if (
            not path.is_relative_to(folder)
            or not path.is_file()
            or r["sample"] in references
        ):
            raise ValueError("Use one FASTA inside the study folder per mock sample")
        seqs = []
        with tables.open_text(path) as handle:
            for line in handle:
                if line.startswith(">"):
                    seqs.append("")
                elif line.strip():
                    if not seqs:
                        raise ValueError("Expected a mock FASTA header")
                    seqs[-1] += line.strip().upper()
        if not seqs or not all(seqs):
            raise ValueError("Empty mock FASTA")
        if not all(set(s) <= set("ACGTRYSWKMBDHVN") for s in seqs):
            raise ValueError("Expected unaligned DNA mock references")
        references[r["sample"]] = sorted(set(seqs))
    selected = {r["run"]: r for r in design if r["role"] in ("choice", "stress")}
    observed = defaultdict(Counter)
    samples = set()
    for r in tables.rows(root / "native_counts.tsv"):
        samples.add(r["sample"])
        if (
            r["run"] in selected
            and r["sample"] in references
            and r.get("stage", "final") == "final"
            and r["feature"] not in spread.RESERVED
            and float(r["count"]) > 0
        ):
            observed[r["run"], r["sample"]][r["feature"]] += float(r["count"])
    rows = []
    for run, r in selected.items():
        for sample, seqs in references.items():
            x = observed[run, sample]
            hits = [
                f
                for f in x
                if len(f) >= 20
                and not set(f.upper()) - set("ACGT")
                and any(f.upper() in s for s in seqs)
            ]
            covered = sum(any(f.upper() in seq for f in hits) for seq in seqs)
            total = sum(x.values())
            rows.append(
                dict(
                    dataset=r["dataset"],
                    run=run,
                    workflow=r["workflow"],
                    role=r["role"],
                    sample=sample,
                    observed=len(x),
                    exact=len(hits),
                    reference_sequences=len(seqs),
                    references_hit=covered,
                    reference_coverage_pct=100 * covered / len(seqs) if total else "",
                    unmatched=len(x) - len(hits),
                    reads=total,
                    unmatched_read_pct=100
                    * sum(n for f, n in x.items() if f not in hits)
                    / total
                    if total
                    else "",
                )
            )
    if set(references) - samples:
        raise ValueError("Unknown mock sample in mocks.tsv")
    return rows


def mock_scores(folder, root, design, status):
    """Score prespecified, strand-oriented mock regions on matched main configurations."""
    from . import joint

    expected = defaultdict(Counter)
    seen = set()
    for r in tables.rows(
        folder / "mock_expected.tsv",
        ["sample", "reference_id", "region", "relative_abundance"],
    ):
        s, key = r["sample"], r["reference_id"]
        region = r["region"].upper()
        value = float(r["relative_abundance"])
        if (
            not s
            or not key
            or (s, key) in seen
            or not 0 <= value <= 1
            or not region
            or set(region) - set("ACGT")
        ):
            raise ValueError(
                "Check mock reference IDs, ACGT regions and expected fractions in mock_expected.tsv."
            )
        seen.add((s, key))
        expected[s][region] += value
    if not expected or any(
        not math.isclose(sum(x.values()), 1, abs_tol=1e-8) for x in expected.values()
    ):
        raise ValueError(
            "Expected relative abundances must sum to one per mock sample."
        )
    finished = {r["run"] for r in status if r["status"] == "finished"}
    configs = joint.normalize(design, folder)
    design_rows = {r["run"]: r for r in design}
    by = defaultdict(list)
    for r in design:
        if r["role"] in ("choice", "matched") and r["run"] in finished:
            by[r["dataset"], r["workflow"]].append(r["run"])
    observed = defaultdict(Counter)
    samples = set()
    for r in tables.rows(root / "native_counts.tsv"):
        s, feature = r["sample"], r["feature"]
        samples.add(s)
        if (
            s not in expected
            or r["run"] not in finished
            or r.get("stage", "final") != "final"
            or feature == "Lost"
        ):
            continue
        hits = (
            [region for region in expected[s] if region in feature.upper()]
            if feature != "Unassigned"
            else []
        )
        observed[r["run"], s][hits[0] if len(hits) == 1 else ""] += float(r["count"])
    if expected.keys() - samples:
        raise ValueError("Unknown sample in mock_expected.tsv")
    scores, options = [], []
    for (d, w), runs in by.items():
        grid = [configs[i] for i in runs]
        for s, truth in expected.items():
            values = {}
            for i, run in enumerate(runs):
                x = observed[run, s]
                depth = sum(x.values())
                if not depth:
                    continue
                score = (
                    sum(abs(x[f] / depth - truth[f]) for f in x.keys() | truth.keys())
                    / 2
                )
                values[i] = score
                scores.append(
                    dict(
                        dataset=d,
                        workflow=w,
                        sample=s,
                        run=run,
                        regions=len(truth),
                        reads=depth,
                        unmatched=x[""],
                        distance=score,
                    )
                )
            pairs = defaultdict(list)
            for step, a, b in joint.contrasts(grid):
                if (
                    a in values
                    and b in values
                    and joint.standard_pair(
                        design_rows[runs[a]], design_rows[runs[b]], step
                    )
                ):
                    for i in (a, b):
                        pairs[step, grid[i][step]].append(values[i])
            for (step, (method, option)), vals in sorted(pairs.items()):
                options.append(
                    dict(
                        dataset=d,
                        workflow=w,
                        sample=s,
                        setting=step,
                        method=method,
                        option=option,
                        matched_pairs=len(vals),
                        mean_distance=math.fsum(vals) / len(vals),
                    )
                )
    return dict(mock_distances=scores, mock_settings=options)


def finding_shares(dataset, ids, out, case):
    """Keep detection separate from missing tests and report both denominators."""
    by_feature = defaultdict(dict)
    for r in out["taxon_profiles"]:
        if r["dataset"] != dataset:
            continue
        if not case:
            state = "not run"
        elif not r["reads"]:
            state = "not detected"
        elif r["log2_effect"] == "" or r["q"] == "":
            state = "can't be compared"
        else:
            state = r["state"]
        r["finding_state"] = state
        by_feature[r["feature"]][r["run"]] = r

    for feature, rows in by_feature.items():
        states = Counter(r["finding_state"] for r in rows.values())
        valid = {
            i: r
            for i, r in rows.items()
            if r["finding_state"] in ("significant", "not significant")
        }
        positive = sum(r["log2_effect"] > 0 for r in valid.values())
        negative = sum(r["log2_effect"] < 0 for r in valid.values())
        hits = states["significant"]
        direction = (
            "positive"
            if positive > negative
            else "negative"
            if negative > positive
            else "tie"
            if valid
            else ""
        )
        support = max(positive, negative)
        evidence = (
            "tested"
            if valid
            else "not run"
            if not case
            else "not detected"
            if states["not detected"] == len(ids)
            else "can't be compared"
        )
        row = dict(
            dataset=dataset,
            feature=feature,
            status=evidence,
            finished=len(ids),
            tested=len(valid),
            not_detected=states["not detected"],
            unavailable=states["can't be compared"],
            not_run=states["not run"],
            positive=positive,
            negative=negative,
            zero_effect=len(valid) - positive - negative,
            direction=direction,
            significant=hits,
            same_direction_fraction=support / len(ids) if valid else "",
            significant_fraction=hits / len(ids) if valid else "",
            same_direction_among_tested=support / len(valid) if valid else "",
            significant_among_tested=hits / len(valid) if valid else "",
        )
        out["finding_stability"].append(row)


def write_depths(root, sections):
    """Retain a status even where a measured depth is unavailable."""
    rows = [r for r in sections["design"] if r["role"] == "choice"]
    status = {r["run"]: r for r in sections["run_status"]}
    depths = {
        (r["run"], r["sample"]): r["depth"]
        for r in sections["sample_metrics"]
        if r["stage"] == "final"
    }
    samples = defaultdict(set)
    for row in sections.get("sample_depth", []):
        samples[row["dataset"]].add(row["sample"])
    excluded = {
        (r["dataset"], r["sample"])
        for r in sections.get("comparison_exclusions", [])
        if r["excluded"] == "sample"
    }
    for d, s in excluded:
        samples[d].add(s)

    def records():
        for item in rows:
            d, run = item["dataset"], item["run"]
            reason = status[run]["reason"]
            for s in sorted(samples[d]):
                value = depths.get((run, s), "")
                if (d, s) in excluded or reason.startswith("PROBE rule"):
                    state = "can't be compared"
                elif value == "":
                    state = "not run"
                else:
                    state = "measured" if value else "not detected"
                yield dict(
                    dataset=d,
                    run=run,
                    workflow=item["workflow"],
                    sample=s,
                    sampling_depth=value,
                    state=state,
                    reason=reason
                    or ("PROBE rule: excluded sample" if (d, s) in excluded else ""),
                )

    if any(samples[r["dataset"]] for r in rows):
        tables.write_rows(root / "pipeline_depth.tsv", records())
