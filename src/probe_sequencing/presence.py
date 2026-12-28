"""Feature detection on the common sample panel, independent of group labels."""

import csv
from collections import Counter, defaultdict
from contextlib import ExitStack
from itertools import combinations
from math import fsum

from . import joint, sequence_matches, spread, tables


def warnings(design, matrices, depth_only):
    totals = defaultdict(Counter)
    for r in design:
        if r["role"] != "choice":
            continue
        for counts in matrices.get(r["run"], {}).get("final", {}).values():
            tally = totals[r["dataset"], r["workflow"]]
            tally["reads"] += sum(n for f, n in counts.items() if f != "Lost")
            tally["unknown"] += counts.get("Unassigned", 0)
    for (d, w), t in sorted(totals.items()):
        if t["reads"]:
            fraction = 1 if d in depth_only else t["unknown"] / t["reads"]
            if fraction > 0.1:
                yield f"{d} · {w}: {100 * fraction:.2f}% of retained reads cannot be compared with other workflows."


def state(status):
    reason = status.get("reason", "")
    if reason == "Missing final counts" or status["status"] == "not run":
        return "not_run"
    if status["status"] in ("empty", "not comparable") or reason.startswith(
        "PROBE rule:"
    ):
        return "not_comparable"
    return status["status"]


def category(n, total, found, workflows):
    if n == 1 and total > 1:
        return "one pipeline only"
    if n == total:
        return "every pipeline"
    if workflows == 1:
        return "some settings"
    if found == 1:
        return "one workflow only"
    if found == workflows:
        return "every workflow, not every setting"
    return "some workflows"


def profiles(matrices, runs):
    counts, abundance = {}, {}
    for run in runs:
        total, relative, detected = Counter(), Counter(), set()
        samples = matrices[run]["final"]
        for sample in samples.values():
            depth = sum(n for f, n in sample.items() if f not in spread.RESERVED)
            for f, n in sample.items():
                if n and f not in spread.RESERVED:
                    total[f] += n
                    if n >= 1:
                        detected.add(f)
                    relative[f] += n / depth / len(samples)
        counts[run] = Counter({f: total[f] for f in sorted(detected)})
        abundance[run] = relative
    return counts, abundance


def summarize(d, version, panel, counts, abundance, writers):
    by_workflow = {}
    mean = Counter()
    for w, runs in panel.items():
        features = Counter()
        for run in runs:
            features.update(counts[run].keys())
            for f, p in abundance[run].items():
                mean[f] += p / len(runs) / len(panel)
        by_workflow[w] = features
    total = sum(map(len, panel.values()))
    groups = defaultdict(list)
    labels = {}
    for f in sorted(mean):
        found = [w for w, c in by_workflow.items() if c[f]]
        n = sum(c[f] for c in by_workflow.values())
        if not n:
            continue
        label = category(n, total, len(found), len(panel))
        labels[f] = label
        groups["group", label].append(f)
        groups["combination", "+".join(found)].append(f)

    # Estimated counts can be positive without reaching one read in any sample.
    if not labels:
        return mean, labels, by_workflow
    mass = fsum(mean[f] for f in labels)

    def share(features):
        return 100 * fsum(mean[f] for f in sorted(features)) / mass

    for (kind, label), fs in sorted(groups.items()):
        writers["presence_summary"]([d, version, kind, label, len(fs), share(fs)])
    for a, b in combinations(panel, 2):
        x, y = by_workflow[a].keys(), by_workflow[b].keys()
        values = [v for fs in (x & y, x - y, y - x) for v in (len(fs), share(fs))]
        writers["workflow_pairs"]([d, version, a, b, *values])
    return mean, labels, by_workflow


def changes(d, rows, configs, counts, abundance, traces, write):
    notes, fates = defaultdict(list), defaultdict(list)
    for w, items in rows.items():
        runs = [r for r in items if r["run"] in counts]
        if not runs:
            continue
        for step, i, j in joint.contrasts([configs[r["run"]] for r in runs]):
            first, second = runs[i], runs[j]
            if not joint.standard_pair(first, second, step):
                continue
            if standard(second):
                first, second = second, first
            a, b = first["run"], second["run"]
            old, new = configs[a][step], configs[b][step]
            x, y = (
                (old[1], new[1]) if old[0] == new[0] else (" ".join(old), " ".join(new))
            )
            label = f"{w} {step.replace('_', ' ')} {x} → {y}"
            row = [d, w, step, a, b, x, y]
            for direction, source, target in (("appears", b, a), ("disappears", a, b)):
                features = sorted(counts[source].keys() - counts[target].keys())
                row.extend(
                    [len(features), 100 * fsum(abundance[source][f] for f in features)]
                )
                for f in features:
                    notes[f].append(f"{label}: {direction}")
                    routes = traces.get((source, target, f), {"not traceable"})
                    fates[f].append(
                        f"{source} → {target}: " + ", ".join(sorted(routes))
                    )
            write(row)
    return notes, fates


def standard(r):
    return r.get("comparison") == "standard" or str(r.get("baseline")).lower() in (
        "true",
        "yes",
        "1",
    )


def routes(sections, merged):
    mapping = (
        {
            (r["dataset"], r["feature"]): r["representative"]
            for r in sections.get("merged_map", [])
        }
        if merged
        else {}
    )
    traces = defaultdict(set)
    for row in sections.get("read_fates", []):
        d, f, target = row["dataset"], row["feature"], row["destination"]
        f = mapping.get((d, f), f)
        target = mapping.get((d, target), target)
        if row["fate"] == "removed":
            fate = "removed"
        elif (
            row["fate"] in ("merged", "reassigned")
            and target
            and target not in spread.RESERVED
        ):
            if target == f:
                continue
            fate = "moved to " + target
        else:
            fate = "not traceable"
        traces[row["option_a"], row["option_b"], f].add(fate)
    return traces


UNAVAILABLE = ("not_comparable", "not_run", "failed")


def write(folder, root, design, matrices, sections, depth_only, prefix="", native=None):
    configs = joint.normalize(design, folder)
    states = {r["run"]: state(r) for r in sections["run_status"]}
    studies = defaultdict(lambda: defaultdict(list))
    for row in design:
        if row["role"] in ("choice", "matched") and row["dataset"] not in depth_only:
            studies[row["dataset"]][row["workflow"]].append(row)
    workflows = list(
        dict.fromkeys(r["workflow"] for r in design if r["role"] == "choice")
    )
    traces = routes(sections, bool(prefix))
    grouped = folder and (folder / "groups.tsv").is_file()
    untested = "not tested" if grouped else ""
    findings = {
        (r["dataset"], r["feature"]): r["conclusion"]
        for r in sections.get(prefix + "conclusions", [])
    }
    common = [
        "pipelines_found",
        "pipelines_total",
        *["pipelines_" + k for k in UNAVAILABLE],
    ]
    fields = [
        w + "_" + k
        for w in workflows
        for k in ("found", "finished", "standard", *UNAVAILABLE)
    ]
    headers = {
        "feature_presence": [
            "dataset",
            "feature",
            *common,
            *fields,
            "workflows_found",
            "workflows_not_found",
            "group",
            "samples_found",
            "mean_reads_when_found",
            "mean_relative_abundance",
            "settings_that_change_it",
            "read_fates",
            "finding",
            "cause",
        ],
        "feature_presence_by_sample": [
            "dataset",
            "sample",
            "feature",
            *common,
            *fields,
        ],
        "presence_summary": "dataset version type group features read_share_pct".split(),
        "workflow_pairs": "dataset version workflow_a workflow_b both both_read_share_pct only_a only_a_read_share_pct only_b only_b_read_share_pct".split(),
        "settings_presence": "dataset workflow setting run_a run_b option_a option_b appeared appeared_read_share_pct disappeared disappeared_read_share_pct".split(),
    }
    grouped_ids = defaultdict(dict)
    if prefix:
        for r in sections["merged_map"]:
            grouped_ids[r["dataset"]][r["feature"]] = r["representative"]
    match_rows = []
    with ExitStack() as stack:
        writers = {}
        for name, header in headers.items():
            stream = stack.enter_context(tables.output(root / (prefix + name + ".tsv")))
            writers[name] = csv.writer(
                stream, delimiter="\t", lineterminator="\n"
            ).writerow
            writers[name](header)
        for d, rows in sorted(studies.items()):
            panel, standards, unavailable = {}, {}, {}
            for w in workflows:
                items = rows.get(w, [])
                main = [r["run"] for r in items if r["role"] == "choice"]
                available = [run for run in main if states[run] == "finished"]
                if available:
                    panel[w] = available
                unavailable[w] = Counter(states[run] for run in main)
                declared = [r["run"] for r in items if standard(r)]
                if len(declared) == 1:
                    standards[w] = declared[0]
                elif not declared and len(items) == 1:
                    standards[w] = items[0]["run"]
            if not panel:
                continue
            rows = {w: rows[w] for w in panel}
            finished = [
                r["run"]
                for items in rows.values()
                for r in items
                if states[r["run"]] == "finished"
            ]
            counts, abundance = profiles(matrices, finished)
            baseline = {w: [run] for w, run in standards.items() if run in counts}
            summarize(d, "standard", baseline, counts, abundance, writers)
            mean, labels, found = summarize(d, "any", panel, counts, abundance, writers)
            notes, fates = changes(
                d,
                rows,
                configs,
                counts,
                abundance,
                traces,
                writers["settings_presence"],
            )
            runs = [run for ids in panel.values() for run in ids]
            missing = [sum(c[k] for c in unavailable.values()) for k in UNAVAILABLE]
            features = sorted(labels)
            samples_found = Counter()
            causes = defaultdict(list)
            for match in sequence_matches.matches(
                d,
                (native or {}).get(d, {}),
                grouped_ids[d],
                panel,
                configs,
                mean,
                found,
            ):
                match_rows.append(match)
                causes[match["feature"]].append(match["cause"])

            def detection(f, hits, values):
                n = sum(c[f] for c in hits.values())
                result = [n, len(runs), *missing]
                for w in workflows:
                    ref = standards.get(w)
                    flag = states.get(ref, "not_run").replace("_", " ")
                    if flag == "finished" and ref not in values:
                        flag = "not comparable"
                    if ref in values:
                        flag = "yes" if values[ref].get(f, 0) >= 1 else "no"
                    result.extend(
                        [
                            hits[w][f] if w in hits else 0,
                            len(panel.get(w, [])),
                            flag,
                            *[unavailable[w][k] for k in UNAVAILABLE],
                        ]
                    )
                return result

            for sample in sorted(matrices[runs[0]]["final"]):
                values = {run: matrices[run]["final"][sample] for run in finished}
                hits = {}
                for w, ids in panel.items():
                    hits[w] = Counter(
                        f for run in ids for f, n in values[run].items() if n >= 1
                    )
                for f in features:
                    cells = detection(f, hits, values)
                    samples_found[f] += int(cells[0] > 0)
                    writers["feature_presence_by_sample"]([d, sample, f, *cells])
            for f in features:
                cells = detection(f, found, counts)
                yes = [w for w, c in found.items() if c[f]]
                no = [w for w, c in found.items() if not c[f]]
                reads = fsum(counts[r][f] for r in runs) / cells[0]
                fate = "; ".join(fates[f]) or (
                    "not traceable" if cells[0] < len(runs) else ""
                )
                writers["feature_presence"](
                    [
                        d,
                        f,
                        *cells,
                        "+".join(yes),
                        "+".join(no),
                        labels[f],
                        samples_found[f],
                        reads,
                        mean[f],
                        "; ".join(notes[f]),
                        fate,
                        findings.get((d, f), untested),
                        " · ".join(causes[f]),
                    ]
                )

    if match_rows:
        tables.write_rows(root / (prefix + "feature_matches.tsv"), match_rows)


def report_data(root, design):
    """Keep sample-level records in the downloads, not in the HTML."""
    names = defaultdict(list)
    for r in design:
        if r["role"] == "choice" and r["workflow"] not in names[r["dataset"]]:
            names[r["dataset"]].append(r["workflow"])
    data = defaultdict(dict)
    for prefix, key in (("", "exact"), ("merged_", "merged")):
        path = root / (prefix + "feature_presence.tsv")
        if not path.exists():
            continue
        for r in tables.rows(path):
            d = r["dataset"]
            workflows = names[d]
            if key not in data[d]:
                data[d][key] = dict(
                    workflows=workflows,
                    finished=[int(r[w + "_finished"]) for w in workflows],
                    unavailable=[
                        [int(r[w + "_" + k]) for k in UNAVAILABLE] for w in workflows
                    ],
                    features=[],
                    summary=[],
                )
            data[d][key]["features"].append(
                [
                    r["feature"],
                    r["group"],
                    float(r["mean_relative_abundance"]) * 100,
                    [int(r[w + "_found"]) for w in workflows],
                    r["settings_that_change_it"],
                    r["read_fates"],
                    r["finding"],
                    r.get("cause", ""),
                ]
            )
        for r in tables.rows(root / (prefix + "presence_summary.tsv")):
            # A matched standard can have detections even when no main run does.
            views = data[r["dataset"]]
            if key not in views:
                views[key] = dict(
                    workflows=[], finished=[], unavailable=[], features=[], summary=[]
                )
            views[key]["summary"].append(
                [
                    r["version"],
                    r["type"],
                    r["group"],
                    int(r["features"]),
                    float(r["read_share_pct"]),
                ]
            )
    return data
