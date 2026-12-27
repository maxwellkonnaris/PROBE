"""Compare named settings across verified workflow reports without pooling shares."""

import math
from collections import Counter, defaultdict
from pathlib import Path

from . import pipelines, reports, tables, tools

REMAINDERS = {"Interactions", "Residual", "Unresolved"}


def datasets(directories):
    seen = set()
    for path in directories:
        root = Path(path)
        reports.verify(root)
        lock = pipelines.check_products(root)
        if not lock["options"].get("workflows"):
            raise ValueError(
                f"{root} needs a finished workflow report with workflow shares."
            )

        def read(file):
            return list(tables.rows(root / file)) if file in lock["products"] else []

        design = {r["run"]: r for r in read("design.tsv")}
        reads = sorted(
            v
            for k, v in lock["inputs"].items()
            if k.lower().endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz"))
        )
        options = defaultdict(lambda: defaultdict(set))
        for r in read("pipeline_options.tsv"):
            w = design[r["run"]]["workflow"]
            options[r["dataset"], w][r["step"]].add((r["method"], r["setting"]))
        failed = {
            design[r["run"]]["dataset"]
            for r in read("run_status.tsv")
            if r["status"] != "finished"
        }
        standard_checks = {
            (r["dataset"], r["workflow"]) for r in read("standard_splits.tsv")
        }
        shares = defaultdict(list)
        for r in read("workflow_shares.tsv"):
            if r["workflow"] != "All":
                r["standard_checked"] = (r["dataset"], r["workflow"]) in standard_checks
                shares[r["dataset"], r["workflow"]].append(r)
        for row in read("workflow_status.tsv"):
            label, w = row["dataset"], row["workflow"]
            name = label.removesuffix(" · genus")
            level = "genus" if name != label else "feature"
            identity = (
                name,
                tuple(reads)
                or lock["inputs"].get(
                    "inputs/counts.tsv", lock["products"].get("counts.tsv")
                ),
            )
            key = identity, level, w
            if key in seen:
                continue
            seen.add(key)
            yield (
                identity,
                name,
                level,
                w,
                options[name, w],
                shares[label, w],
                name in failed or int(row["failed"]) + int(row["empty"]) > 0,
            )


def summarize(directories, output):
    studies = {}
    labels = Counter()
    groups = defaultdict(list)
    for identity, name, level, w, options, shares, failed in datasets(directories):
        if identity not in studies:
            labels[name] += 1
            studies[identity] = (
                name if labels[name] == 1 else f"{name} ({labels[name]})"
            )
        groups[level, w].append((studies[identity], options, shares, failed))
    if not groups:
        raise ValueError("No primary workflows found in these reports.")
    details, ranges, issues, candidates = [], [], [], []
    for (level, w), runs in sorted(groups.items()):
        outcomes = {r["outcome"] for _, _, rows, _ in runs for r in rows}
        lists = {
            tuple(sorted((k, len(v) > 1) for k, v in options.items()))
            for _, options, _, _ in runs
        }
        for outcome in sorted(
            outcomes or {"unavailable"}, key=lambda m: (m != "composition", m)
        ):
            by_setting = defaultdict(list)
            wins = Counter()
            records = []
            competitive = True
            for d, options, rows, failed in runs:
                rows = [r for r in rows if r["outcome"] == outcome]
                if rows and all(float(r["total"]) == 0 for r in rows):
                    records.append((d, {}, "no variation", []))
                    continue
                flags = []
                if len(lists) > 1:
                    flags.append("different settings lists")
                if failed:
                    flags.append("failed or empty runs")
                if not rows or any(
                    r["split_variance"] == "" and not r.get("standard_checked")
                    for r in rows
                ):
                    flags.append("no noise check")
                values = {
                    r["source"]: float(r["share_pct"])
                    for r in rows
                    if r["source"] not in REMAINDERS and r["share_pct"] != ""
                }
                if len(values) == 1:
                    competitive = False
                high = max(values.values(), default=0)
                leaders = sorted(
                    k
                    for k, v in values.items()
                    if high > 1e-10 and math.isclose(v, high, abs_tol=1e-10)
                )
                if len(leaders) == 1:
                    wins[leaders[0]] += 1
                elif leaders:
                    flags.append("tied leaders")
                else:
                    flags.append("no estimable leading setting")
                if flags:
                    issues.append(
                        dict(
                            dataset=d,
                            level=level,
                            workflow=w,
                            outcome=outcome,
                            flags=", ".join(flags),
                        )
                    )
                for k, v in values.items():
                    by_setting[k].append(v)
                records.append((d, values, ", ".join(leaders) or "Unavailable", flags))
            for k, vals in sorted(
                by_setting.items(), key=lambda x: (-wins[x[0]], x[0])
            ):
                ranges.append(
                    dict(
                        level=level,
                        workflow=w,
                        outcome=outcome,
                        setting=k,
                        top_in=wins[k],
                        datasets=len(runs),
                        measured_in=len(vals),
                        lowest_pct=min(vals),
                        highest_pct=max(vals),
                    )
                )
                if competitive and wins[k]:
                    candidates.append(ranges[-1])
            for d, values, top, flags in records:
                for k in sorted(by_setting) or ["Unavailable"]:
                    vals = by_setting.get(k, [])
                    details.append(
                        dict(
                            dataset=d,
                            level=level,
                            workflow=w,
                            outcome=outcome,
                            top_setting=top,
                            setting=k,
                            share_pct=values.get(k, ""),
                            top_in=wins[k],
                            datasets=len(runs),
                            lowest_pct=min(vals, default=""),
                            highest_pct=max(vals, default=""),
                            flags=", ".join(flags) or "None",
                        )
                    )
    title = "No unique leader among workflows comparing at least two varied settings."
    if candidates:
        r = max(
            candidates,
            key=lambda r: (
                r["outcome"] == "composition",
                r["level"] == "feature",
                r["top_in"],
                r["datasets"],
            ),
        )
        setting = {
            "truncation": "Cut length",
            "pool": "Pooling",
            "max_ee": "Expected-error limit",
        }.get(r["setting"], r["setting"].replace("_", " ").capitalize())
        outcome = {"composition": "relative abundance", "counts": "sampled counts"}.get(
            r["outcome"], r["outcome"]
        )
        title = f"{setting} was the top {r['workflow']} setting for {outcome} in {r['top_in']} of {r['datasets']} dataset{'s' if r['datasets'] != 1 else ''}."
        if r["level"] == "genus":
            title = "At genus level, " + title[0].lower() + title[1:]
    notes = [
        "Each dataset counts once per workflow and level. Top counts unique winners only. Ties and unavailable results remain in the denominator. Ranges use measured shares only.",
        "Settings match by name. Values such as cut lengths may differ. The headline requires at least two varied settings. Interactions and residuals are excluded from the ranking. Blank shares are unavailable.",
    ]
    if issues:
        notes.append(
            "Review flags for "
            + ", ".join(sorted({r["dataset"] for r in issues}))
            + ". See the Checks tab for affected outcomes."
        )
    with tools.workdir(output) as root:
        return reports.save(
            root,
            "summary",
            title,
            dict(datasets=len(studies), reports=len(directories)),
            dict(setting_ranges=ranges, checks=issues, dataset_summary=details),
            notes,
        )
