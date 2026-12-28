"""Crossed taxonomy comparisons on finished, native counts only."""

import csv
import json
import re
import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

import numpy as np

from . import aldex, cleanup, reads, report_limits, stability, study, tables, workflows

RANKS = {"genus": 5, "family": 4, "phylum": 1}
CUTS = (50, 80)
UNKNOWN = "Unclassified"
PARTS = ("workflows", "settings", "database", "cutoff", "combined")
GROUPS = (
    "same genus",
    "same genus under another name",
    "split or combined",
    "classified in one database only",
    "unclassified in both",
)


def references(folder, candidates=False):
    rules = [
        (r"silva.*?(\d{3}(?:[._]\d+)?)", (138, 2)),
        (r"(?:greengenes2|gg2).*?(\d{4}[._-]\d{2})", (2024, 9)),
        (r"rdp.*?(\d{1,2})", (19,)),
        (r"gtdb.*?(\d{3}|86\b)", (232,)),
    ]
    for path in sorted((folder / "taxonomy").glob("*")):
        if not path.is_file() or not path.name.endswith((".fa", ".fa.gz")):
            continue
        release, older = "local", False
        for pattern, current in rules:
            match = re.search(pattern, path.name, re.I)
            if match:
                release = re.sub("[_-]", ".", match[1])
                older = tuple(map(int, release.split("."))) < current
                break
        if re.search(r"(?:greengenes|gg)[_-]?(?:13|12)[._]", path.name, re.I):
            older, release = True, "legacy"
        yield path, release, older, not older or candidates


def classify(path, features, seed):
    code = """args <- commandArgs(TRUE)
set.seed(as.integer(args[2]))
x <- readLines("seq")
a <- dada2::assignTaxonomy(x, args[1], minBoot=0, outputBootstraps=TRUE, multithread=1)
stopifnot(ncol(a$tax)>=6, identical(rownames(a$tax),x), identical(rownames(a$boot),x))
write.table(cbind(a$tax[,1:6,drop=FALSE], a$boot[,1:6,drop=FALSE]),"calls",
            sep="\\t",na="",quote=FALSE,row.names=FALSE,col.names=FALSE)"""
    with TemporaryDirectory() as td:
        tmp = Path(td)
        (tmp / "seq").write_text("\n".join(features) + "\n", encoding="utf8")
        workflows.invoke(
            ["Rscript", "--vanilla", "-e", code, path.resolve(), seed], tmp
        )
        result = {}
        for f, line in zip(
            features,
            (tmp / "calls").read_text(encoding="utf8").splitlines(),
            strict=True,
        ):
            fields = line.split("\t")
            if len(fields) != 12:
                raise ValueError(
                    f"{path.name}: expected six ranks through genus and six bootstraps"
                )
            result[f] = (fields[:6], [int(x) if x else 0 for x in fields[6:]])
        return result


def calls(root, paths, features, seed, verified):
    if any(re.fullmatch("[ACGTN]+", f, re.I) is None for f in features):
        raise ValueError(
            "taxonomy/ requires native DNA sequences in the feature column."
        )
    saved = {}
    if verified:
        for row in tables.rows(verified):
            if row["cutoff"] == "50":
                saved.setdefault(row["database"], {})[row["feature"]] = (
                    row["raw_lineage"].split(";"),
                    json.loads(row["bootstraps"]),
                )
    sources = (
        (p.name, saved[p.name] if verified else classify(p, features, seed))
        for p in paths
    )
    return assignments(root, features, sources)


def assignments(root, features, sources):
    result = {}

    def rows():
        for db, raw in sources:
            for cut in CUTS:
                mapping = result[db, cut] = {}
                for f in features:
                    lineage, boot = raw[f]
                    names = []
                    for v, b in zip(lineage, boot, strict=True):
                        name = re.sub(r"^[dkpcofg]__", "", v.strip(), flags=re.I)
                        if b < cut or name.lower() in (
                            "na",
                            "unknown",
                            "unclassified",
                            "unassigned",
                            "uncultured",
                        ):
                            name = ""
                        names.append(name)
                    mapping[f] = names
                    yield dict(
                        feature=f,
                        database=db,
                        cutoff=cut,
                        lineage=";".join(names),
                        genus=names[5] or UNKNOWN,
                        bootstrap=boot[5],
                        bootstraps=json.dumps(boot),
                        raw_lineage=";".join(lineage),
                    )

    tables.write_rows(root / "taxonomy_assignments.tsv", rows())
    return result


def aliases(folder):
    path = folder / "taxonomy" / "synonyms.tsv"
    if not path.exists():
        path = folder / "synonyms.tsv"
    result = {}
    if path.exists():
        for r in tables.rows(path, ["database", "name", "canonical"]):
            key = (r.get("rank", "genus"), r["database"], r["name"])
            if (
                key in result
                or key[0] not in RANKS
                or not all(key)
                or not r["canonical"]
                or r["canonical"] == UNKNOWN
            ):
                raise ValueError(
                    "Supply unique rank, database, name and a valid canonical name in synonyms.tsv"
                )
            result[key] = r["canonical"]
    return result


def membership(labels):
    groups = defaultdict(set)
    for i, name in enumerate(labels):
        if name != UNKNOWN:
            groups[name].add(i)
    return {g: frozenset(ix) for g, ix in groups.items()}


def matched_names(a, b):
    """Equal nonempty memberships restricted to sequences called on both sides."""
    shared = set().union(*a.values()) & set().union(*b.values())
    right = {ix & shared: name for name, ix in b.items() if ix & shared}
    return {
        (name, right[key]) for name, ix in a.items() if (key := ix & shared) in right
    }


def reconcile(labels, dbs, synonyms, rank):
    """Keep identical names together and never collapse taxa in one database."""
    members = {key: membership(v) for key, v in labels.items()}
    # Both cutoffs use the same calls. Use the most inclusive one to avoid
    # inferring a rename when the stricter cutoff has hidden part of a split.
    coverage = {db: members[db, min(CUTS)] for db in dbs}
    owners = defaultdict(set)
    aliases = {}
    for db, groups in coverage.items():
        for name in groups:
            owners[name].add(db)
            alias = synonyms.get((rank, db, name))
            if alias and aliases.setdefault(name, alias) != alias:
                raise ValueError(f"Conflicting synonyms for {name}")

    canonical = {name: name for name in owners}
    explicit = defaultdict(set)
    for name, alias in aliases.items():
        explicit[alias].add(name)
        if alias in owners:
            explicit[alias].add(alias)
        if alias in aliases and aliases[alias] != alias:
            raise ValueError(f"Conflicting synonyms for {alias}")

    def distinct(names):
        seen = set()
        for name in names:
            if seen.intersection(owners[name]):
                return False
            seen.update(owners[name])
        return True

    reserved = set()
    for alias, names in explicit.items():
        if distinct(names):
            canonical.update(dict.fromkeys(names, alias))
            reserved.update(names)

    matches = Counter()
    for a, b in combinations(dbs, 2):
        for x, y in matched_names(coverage[a], coverage[b]):
            if x != y and not (
                x in reserved and y in reserved and canonical[x] != canonical[y]
            ):
                matches[tuple(sorted((x, y)))] += 1

    links = defaultdict(set)
    for (x, y), count in matches.items():
        if count == len(owners[x]) * len(owners[y]):
            links[x].add(y)
            links[y].add(x)
    # Only merge mutually supported names, never a chain of partial matches.
    visited = set()
    for name in sorted(links):
        if name in visited:
            continue
        group = links[name] | {name}
        if any(links[x] | {x} != group for x in group):
            continue
        visited.update(group)
        targets = {canonical[x] for x in group & reserved}
        if len(targets) > 1:
            continue
        if targets:
            label = targets.pop()
            group = group | explicit[label]
        else:
            label = " / ".join(sorted(group))
            if label in owners or label in explicit:
                continue
        if distinct(group):
            canonical.update(dict.fromkeys(group, label))
            if label in explicit:
                explicit[label].update(group)

    aligned = {
        key: [canonical.get(g, UNKNOWN) for g in values]
        for key, values in labels.items()
    }
    return aligned, members


def pair_groups(left, right, a, b, *, aligned=None):
    if aligned is None:
        pairs = matched_names(a, b)
        same = (
            (x, y) in pairs and x not in b and y not in a for x, y in zip(left, right)
        )
    else:
        same = (x == y for x, y in zip(*aligned, strict=True))
    for x, y, equivalent in zip(left, right, same, strict=True):
        if x == UNKNOWN or y == UNKNOWN:
            yield 4 if x == y else 3
        elif x == y:
            yield 0
        else:
            yield 1 if equivalent else 2


def components(x, workflows):
    """Population variance for pipeline x database x cutoff x taxon proportions."""
    # Remove a fixed reference before weighting so constant taxa have exactly zero variance.
    origin = x[0, 0, 0]
    x = np.subtract(x, origin, dtype=float)
    w = study.weights(workflows)
    p = x.mean(axis=(1, 2))
    means = np.stack(
        [
            p[[v == name for v in workflows]].mean(axis=0)
            for name in dict.fromkeys(workflows)
        ]
    )
    center = means.mean(axis=0)
    between = means.var(axis=0)
    within = np.mean(
        [
            p[[v == name for v in workflows]].var(axis=0)
            for name in dict.fromkeys(workflows)
        ],
        axis=0,
    )
    t = np.einsum("i,ijkl->jkl", w, x)
    database = t.mean(axis=1).var(axis=0)
    cutoff = t.var(axis=1).mean(axis=0)

    def variance(centered):
        return np.einsum("i,ijkl,ijkl->l", w, centered, centered) / (
            x.shape[1] * x.shape[2]
        )

    # Reuse the private working array for deviations, then interaction residuals.
    x -= center
    total = variance(x)
    x -= (p - center)[:, None, None, :]
    x -= t - center
    combined = variance(x)
    parts = np.array([between, within, database, cutoff, combined])
    parts[parts < 1e-30] = 0
    if not np.allclose(parts.sum(axis=0), total, rtol=1e-10, atol=1e-28):
        raise ArithmeticError("Taxonomy variance components do not sum to the total")
    return center + origin, parts


def direction(values):
    if any(v == 0 for v in values) or (1 in values and -1 in values):
        return "no"
    if None in values:
        return "incomplete"
    return "positive" if values[0] == 1 else "negative"


def findings(folder, d, runs, native, samples, features, aligned, opts):
    if not (folder / "groups.tsv").exists():
        return [], {}
    groups, pairs = {}, {}
    for r in tables.rows(folder / "groups.tsv"):
        s = r["sample"]
        if r["dataset"] == d and s in samples:
            groups[s] = r["group"]
            if r.get("pair"):
                pairs[s] = r["pair"]
    levels = sorted(set(groups.values()))
    if not groups:
        return [], {}
    if len(levels) != 2 or set(groups) != set(samples):
        return [], {
            "unavailable": "Two groups and a label for every sample are required."
        }
    defaults = {g.lower(): g for g in levels}
    case = opts.get("case") or defaults.get("case", levels[1])
    control = opts.get("control") or next(g for g in levels if g != case)
    if pairs and pairs.keys() != groups.keys():
        return [], {"unavailable": "Pair IDs must be supplied for every sample."}
    blocks = folder / "blocks.tsv"
    if blocks.exists():
        units = {
            r["sample"]: r["block"]
            for r in tables.rows(blocks)
            if r["dataset"] == d and r["sample"] in samples
        }
        if len(set(units.values())) < len(units) and units != pairs:
            return [], {
                "unavailable": "Repeated samples require matching pair identifiers."
            }
    count = len(runs) * len(aligned)
    print(
        f"{d} · {count} genus ALDEx3 fits, estimated {count * (2 + 3 * opts['da_draws'] / 1000):.0f} seconds "
        f"(rough serial estimate, {opts['da_draws']} draws), {case} minus {control}, gamma 0.5.",
        file=sys.stderr,
        flush=True,
    )
    taxa = sorted({g for groupset in aligned.values() for g in groupset} - {UNKNOWN})
    rows = []
    states = defaultdict(list)
    all_states = defaultdict(list)
    for run in runs:
        rid = run["run"]
        for (db, cut), labels in aligned.items():
            names = dict(zip(features, labels))
            cols = defaultdict(lambda: [0.0] * len(samples))
            for i, s in enumerate(samples):
                for f, n in native[rid][s].items():
                    if n:
                        cols[names.get(f, UNKNOWN)][i] += n
            order = sorted(cols)
            error = ""
            try:
                if any(not float(x).is_integer() for row in cols.values() for x in row):
                    raise ValueError("ALDEx3 requires observed integer counts")
                result, _, _ = aldex.compare(
                    order,
                    samples,
                    [cols[k] for k in order],
                    groups,
                    case,
                    control,
                    pairs or None,
                    opts["da_draws"],
                    0.5,
                    opts["seed"],
                )
                lookup = {r["feature"]: r for r in result}
            except (ValueError, ImportError) as exc:
                error = str(exc).splitlines()[0][:300]
                lookup = {}
            for g in taxa:
                result = lookup.get(g)
                call = stability.classification(result) if result else None
                state = call[1] if call else (0 if g not in cols else None)
                states[rid, cut, g].append(state)
                all_states[g].append(state)
                rows.append(
                    dict(
                        dataset=d,
                        genus=g,
                        workflow=run["workflow"],
                        run=rid,
                        database=db,
                        cutoff=cut,
                        case=case,
                        control=control,
                        gamma=0.5,
                        status="not detected"
                        if g not in cols
                        else "tested"
                        if call
                        else "unavailable",
                        reason=error if g in cols and not call else "",
                        mean_log2_effect=call[0] if call else "",
                        q=result["p_adj_bh"] if call else "",
                    )
                )
    across = {g: direction(vals) for g, vals in all_states.items()}
    by_run = {k: direction(v) for k, v in states.items()}
    by_cut = {
        cut: {
            g: direction([v for r in runs for v in states[r["run"], cut, g]])
            for g in taxa
        }
        for cut in CUTS
    }
    for row in rows:
        g = row["genus"]
        row["every_database"] = by_run[row["run"], row["cutoff"], g]
        row["every_pipeline_database"] = by_cut[row["cutoff"]][g]
        row["every_pipeline_database_cutoff"] = across[g]
    return rows, dict(
        case=case,
        control=control,
        all=across,
        by_cut=by_cut,
        per_run={
            cut: {
                g: sum(
                    by_run[r["run"], cut, g] in ("positive", "negative") for r in runs
                )
                for g in taxa
            }
            for cut in CUTS
        },
        total=len(runs),
    )


def rank_view(
    rank,
    d,
    dbs,
    calls_by_db,
    features,
    runs,
    native,
    samples,
    standard,
    synonyms,
    output,
    opts,
    folder,
):
    raw = {
        k: [v[f][RANKS[rank]] or UNKNOWN for f in features]
        for k, v in calls_by_db.items()
    }
    labels, members = reconcile(raw, dbs, synonyms, rank)
    taxa = sorted({g for values in labels.values() for g in values} - {UNKNOWN}) + [
        UNKNOWN
    ]
    index = {g: i for i, g in enumerate(taxa)}
    feature_index = {f: i for i, f in enumerate(features)}
    groups = {
        k: np.array([index[g] for g in values] + [index[UNKNOWN]])
        for k, values in labels.items()
    }
    workflows = [r["workflow"] for r in runs]
    weights = study.weights(workflows)
    mu = np.zeros(len(taxa))
    parts = np.zeros((5, len(taxa)))
    frequencies = np.zeros((len(runs), len(features) + 1))
    for sample in samples:
        counts = np.zeros_like(frequencies)
        for i, r in enumerate(runs):
            for f, n in native[r["run"]][sample].items():
                counts[i, feature_index.get(f, -1)] += n
        depth = counts.sum(axis=1)
        fractions = counts / depth[:, None]
        frequencies += fractions / len(samples)
        array = np.empty((len(runs), len(dbs), 2, len(taxa)))
        for j, db in enumerate(dbs):
            for k, cut in enumerate(CUTS):
                for i, r in enumerate(runs):
                    totals = np.bincount(
                        groups[db, cut], weights=counts[i], minlength=len(taxa)
                    )
                    array[i, j, k] = totals / depth[i]
                    if rank == "genus":
                        for t in np.flatnonzero(totals):
                            output(
                                "taxonomy_counts",
                                dict(
                                    dataset=d,
                                    run=r["run"],
                                    workflow=r["workflow"],
                                    sample=sample,
                                    database=db,
                                    cutoff=cut,
                                    genus=taxa[t],
                                    count=totals[t],
                                    depth=depth[i],
                                ),
                            )
        means, v = components(array, workflows)
        mu += means / len(samples)
        parts += v / len(samples)
        for i, g in enumerate(taxa):
            output(
                rank + "_variability",
                dict(
                    dataset=d,
                    sample=sample,
                    **{rank: g},
                    mean=means[i],
                    total_variance=v[:, i].sum(),
                    **dict(zip(PARTS, v[:, i])),
                ),
            )
    mass = weights @ frequencies
    view = dict(databases={}, pairs={}, rows=[], findings={})
    if rank == "genus":
        findings_rows, view["findings"] = findings(
            folder, d, runs, native, samples, features, labels, opts
        )
        for row in findings_rows:
            output("genus_findings", row)
    for cut in CUTS:
        db_rows = []
        for db in dbs:
            known = np.array([g != UNKNOWN for g in raw[db, cut]] + [False])
            pct = 100 * mass[known].sum()
            n = len(members[db, cut])
            db_rows.append([db, pct, n])
            output(
                "taxonomy_summary",
                dict(
                    dataset=d,
                    rank=rank,
                    database=db,
                    cutoff=cut,
                    standard=cut == standard,
                    classified_pct=pct,
                    taxa=n,
                ),
            )
        view["databases"][cut] = db_rows
        pair_rows = []
        for a, b in combinations(dbs, 2):
            ids = np.array(
                list(
                    pair_groups(
                        raw[a, cut],
                        raw[b, cut],
                        members[a, cut],
                        members[b, cut],
                        aligned=(labels[a, cut], labels[b, cut]),
                    )
                )
            )
            mismatch = groups[a, cut] != groups[b, cut]
            change = 100 * frequencies[:, mismatch].sum(axis=1)
            pair = dict(dataset=d, rank=rank, first=a, second=b, cutoff=cut)
            for r, value in zip(runs, change):
                output(
                    "taxonomy_changes",
                    dict(
                        **pair,
                        run=r["run"],
                        workflow=r["workflow"],
                        different_pct=value,
                    ),
                )
            rows = []
            for i, group in enumerate(GROUPS):
                group = group.replace("genus", rank)
                number = int((ids == i).sum())
                pct = 100 * (mass[:-1][ids == i].sum() + (mass[-1] if i == 4 else 0))
                output(
                    "taxonomy_pairs",
                    dict(**pair, group=group, sequences=number, read_share_pct=pct),
                )
                rows.append([group, number, pct])
            pair_rows.append([a, b, rows, float(weights @ change)])
        view["pairs"][cut] = pair_rows
    details = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for key, values in labels.items():
        for i, g in enumerate(values):
            details[g][key][raw[key][i]].append(i)
    for i in np.argsort(-mu, kind="stable"):
        g = taxa[i]
        detail = []
        for cut in CUTS:
            found = [db for db in dbs if (db, cut) in details[g]]
            status = (
                "unclassified"
                if g == UNKNOWN
                else "every database"
                if len(found) == len(dbs)
                else "one database"
                if len(found) == 1
                else "some databases"
                if found
                else "none"
            )
            names = {db: list(details[g].get((db, cut), {})) for db in dbs}
            output(
                rank + "_presence",
                dict(
                    dataset=d,
                    **{rank: g},
                    cutoff=cut,
                    group=status,
                    databases_found=len(found),
                    databases_total=len(dbs),
                    names=json.dumps(names, sort_keys=True),
                ),
            )
            detail.append([status, [details[g].get((db, cut), {}) for db in dbs]])
        total = parts[:, i].sum()
        view["rows"].append(
            [
                g,
                100 * mu[i],
                (100 * parts[:, i] / total).tolist() if total else [],
                detail,
            ]
        )
    return view


def removals(output, d, db_calls, features, runs, native, opts):
    for (db, cut), mapping in db_calls.items():
        for mode in ("organelles", "extended"):
            removed = {
                f
                for f in features
                if cleanup.exclude(
                    ";".join(mapping[f]).strip(";"),
                    mode,
                    opts.get("remove_archaea", False),
                )
            }
            for row in runs:
                totals = Counter()
                for col in native[row["run"]].values():
                    totals.update(col)
                output(
                    "taxonomy_removals",
                    dict(
                        dataset=d,
                        database=db,
                        cutoff=cut,
                        mode=mode,
                        workflow=row["workflow"],
                        run=row["run"],
                        features=sum(totals[f] > 0 for f in removed),
                        reads=sum(totals[f] for f in sorted(removed)),
                    ),
                )


def preview(data):
    if report_limits.size(data) <= report_limits.LIMIT:
        return data
    for panel in data.values():
        panel.pop("features", None)
        for rank in panel.get("ranks", {}).values():
            for row in rank["rows"]:
                row[3] = [
                    [status, [list(detail) for detail in details]]
                    for status, details in row[3]
                ]
    while report_limits.size(data) > report_limits.LIMIT:
        panels = [
            rank for panel in data.values() for rank in panel.get("ranks", {}).values()
        ]
        if not any(len(rank["rows"]) > 20 for rank in panels):
            return {
                d: {
                    "note": "Taxonomy preview exceeds 20 MB. See taxonomy_summary.tsv and genus_variability.tsv."
                }
                for d in data
            }
        for rank in panels:
            rank.setdefault("total", len(rank["rows"]))
            del rank["rows"][max(20, len(rank["rows"]) // 2) :]
    return data


def analyze(
    folder,
    root,
    design,
    status,
    matrices,
    opts,
    verified=None,
    demo_taxonomy=None,
    annotations=None,
):
    from contextlib import ExitStack

    panels = study.main_runs(design, status)
    refs = list(references(folder, opts.get("include_candidates")))
    fixed = next(
        (
            name
            for name in ("taxonomy.tsv", "genus.fa.gz", "genus.fa")
            if (folder / name).is_file()
        ),
        "none",
    )
    if refs:
        tables.write_rows(
            root / "taxonomy_databases.tsv",
            (
                dict(
                    database=p.name,
                    release=release,
                    sha256=reads.fingerprint(p),
                    tier="candidate" if older else "main",
                    included=active,
                    sequence_filter_reference=fixed,
                    seed=opts["seed"],
                )
                for p, release, older, active in refs
            ),
        )
    paths = [p for p, _, _, active in refs if active]
    if not paths and not demo_taxonomy:
        return {
            r["dataset"]: {
                "note": "No eligible training files in taxonomy/. Comparison skipped."
            }
            for r in design
        }
    releases = {p.name: release for p, release, _, active in refs if active}
    selected = {
        r["run"]: set(matrices[r["run"]]["final"])
        for runs in panels.values()
        for r in runs
    }
    native = defaultdict(lambda: defaultdict(Counter))
    source = (
        folder / "counts.tsv"
        if (folder / "design.tsv").is_file()
        else root / "native_counts.tsv"
    )
    if not selected:
        return {r["dataset"]: {"note": "No finished main pipelines."} for r in design}
    for row in tables.rows(source):
        run, s, f = row["run"], row["sample"], row["feature"]
        if (
            s in selected.get(run, ())
            and row.get("stage", "final") == "final"
            and f != "Lost"
            and float(row["count"]) > 0
        ):
            native[run][s][f] += float(row["count"])

    def unique(runs):
        return sorted(
            {
                f
                for r in runs
                for v in native[r["run"]].values()
                for f in v
                if f != "Unassigned"
            }
        )

    all_features = unique([r for runs in panels.values() for r in runs])
    if not all_features:
        return {d: {"note": "No native sequences to classify."} for d in panels}
    if demo_taxonomy:
        releases = dict.fromkeys(demo_taxonomy, "Simulated")
        mapping = assignments(root, all_features, demo_taxonomy.items())
    else:
        mapping = calls(root, paths, all_features, opts["seed"], verified)
    dbs = list(releases)
    synonyms = aliases(folder)
    data = {}
    standard_rows = []
    with ExitStack() as stack:
        writers = {}

        def output(name, row):
            if name not in writers:
                stream = stack.enter_context(tables.output(root / (name + ".tsv")))
                writers[name] = csv.DictWriter(
                    stream, fieldnames=list(row), delimiter="\t"
                )
                writers[name].writeheader()
            writers[name].writerow(row)

        for d, runs in panels.items():
            features = unique(runs)
            if not features:
                continue
            standard = 50 if median(map(len, features)) <= 250 else 80
            if annotations is not None:
                db = min(dbs)
                annotations[d] = (
                    db,
                    standard,
                    {f: mapping[db, standard][f][5] or UNKNOWN for f in features},
                )
            samples = sorted(selected[runs[0]["run"]])
            if any(set(native[r["run"]]) != set(samples) for r in runs):
                raise ValueError(
                    f"{d}: native counts do not cover the same retained samples"
                )
            removals(output, d, mapping, features, runs, native, opts)
            ranks = {
                rank: rank_view(
                    rank,
                    d,
                    dbs,
                    mapping,
                    features,
                    runs,
                    native,
                    samples,
                    standard,
                    synonyms,
                    output,
                    opts,
                    folder,
                )
                for rank in RANKS
            }
            data[d] = dict(
                standard=standard, releases=releases, features=features, ranks=ranks
            )
            if len(dbs) == 1:
                standard_rows.extend(
                    dict(
                        dataset=d,
                        feature=f,
                        genus=mapping[dbs[0], standard][f][5] or UNKNOWN,
                    )
                    for f in features
                )
    if (
        standard_rows
        and fixed in ("none", "taxonomy.tsv")
        and not (folder / "genus.tsv").exists()
    ):
        tables.write_rows(root / "taxonomy_standard.tsv", standard_rows)
    return preview(data)


def standard_counts(native, design, path):
    """Reuse single-reference calls in the existing genus selector."""
    mapping = {(r["dataset"], r["feature"]): r["genus"] for r in tables.rows(path)}
    owners = {r["run"]: r["dataset"] for r in design}
    matrices = {}
    for r in tables.rows(native):
        if r.get("stage", "final") != "final":
            continue
        run, f = r["run"], r["feature"]
        counts = matrices.setdefault(run, {"final": {}})["final"].setdefault(
            r["sample"], Counter()
        )
        label = "Lost" if f == "Lost" else mapping.get((owners[run], f), UNKNOWN)
        counts[label] += float(r["count"])
    return matrices


def feature_labels(folder, root, native, annotations):
    """Label a shared code using its most abundant native variant, before preview limits."""
    legacy = root / "genus_map.tsv"
    if not annotations and legacy.exists():
        source = next(
            (
                n
                for n in ("genus.tsv", "genus.fa", "genus.fa.gz")
                if (folder / n).is_file()
            ),
            legacy.name,
        )
        calls = {r["feature"]: r["genus"] for r in tables.rows(legacy)}
        annotations = dict.fromkeys(native, (source, None, calls))
    labels = {}
    for dataset, (source, cutoff, calls) in annotations.items():
        profiles = native.get(dataset, {})
        names = {}
        for feature, variants in profiles.items():
            if not feature.startswith("SR-"):
                continue
            support = Counter()
            for (_, seq), count in variants.items():
                support[seq] += count
            seq = min(support, key=lambda s: (-support[s], s))
            name = calls.get(seq, UNKNOWN)
            names[feature] = UNKNOWN if name in ("", "Unassigned") else name
        if names:
            labels[dataset] = dict(source=source, cutoff=cutoff, names=names)
    return labels


def label_tables(root, design, labels):
    """Append names in the new output directory before checksums are frozen."""
    if not labels:
        return
    owners = {r["run"]: r["dataset"] for r in design}
    single = next(iter(labels)) if len(labels) == 1 else None
    with TemporaryDirectory(dir=root) as scratch:
        for path in sorted(root.glob("*.tsv")):
            key = "shared" if path.name == "feature_map.tsv" else "feature"
            with tables.open_text(path) as stream:
                reader = csv.DictReader(stream, delimiter="\t")
                fields = reader.fieldnames or []
                if key not in fields or "genus" in fields:
                    continue
                if not any(r[key].startswith("SR-") for r in reader):
                    continue
                stream.seek(0)
                reader = csv.DictReader(stream, delimiter="\t")
                temp = Path(scratch) / path.name
                with tables.open_text(temp, "wt") as out:
                    writer = csv.DictWriter(
                        out, [*fields, "genus"], delimiter="\t", lineterminator="\n"
                    )
                    writer.writeheader()
                    for row in reader:
                        d = row.get("dataset", owners.get(row.get("run"), single))
                        name = ""
                        if d in labels and row[key].startswith("SR-"):
                            name = labels[d]["names"].get(row[key], UNKNOWN)
                        writer.writerow(dict(row, genus=name))
            temp.replace(path)
