"""Seeded workflow designs and their pre-run inventory."""

import json
import math
import random
import sys
from collections import defaultdict

from .settings import CLEANUP


def mixed(menu, seed, workflow):
    """Balance each marginal while splitting duplicate prefixes as evenly as possible."""
    rng = random.Random(f"{seed}:{workflow}")
    n = min(16, math.prod(map(len, menu.values())))
    rows = [{} for _ in range(n)]
    keys = list(menu)
    rng.shuffle(keys)
    groups = [list(range(n))]
    for key in keys:
        values = list(menu[key])
        rng.shuffle(values)
        rng.shuffle(groups)
        offset = 0
        children = []
        for group in groups:
            rng.shuffle(group)
            buckets = defaultdict(list)
            for i in group:
                value = values[offset % len(values)]
                offset += 1
                rows[i][key] = value
                buckets[value].append(i)
            children.extend(buckets.values())
        groups = children
    # The maximum prefix multiplicity after each step is ceil(previous / levels).
    return [tuple(row[k] for k in menu) for row in rows]


def schedule(menu, seed, workflow):
    standard = tuple(v[0] for v in menu.values())
    contrasts = {standard: "standard"}
    for i, (key, values) in enumerate(menu.items()):
        for value in values[1:]:
            contrasts[standard[:i] + (value,) + standard[i + 1 :]] = key
    for values in mixed(menu, seed, workflow):
        yield dict(zip(menu, values)), "choice", contrasts.pop(values, "")
    for values, key in contrasts.items():
        yield dict(zip(menu, values)), "matched", key


def native_key(row):
    config = json.loads(row["configuration"])
    return (
        row["workflow"],
        row["role"] if row["role"].startswith("half") else "full",
        tuple(sorted((k, v[1]) for k, v in config.items() if k not in CLEANUP)),
    )


def inventory(design, levels, names, options, reads):
    missing = dict(
        primers="no primers supplied",
        merged_length="no length range",
        non_target="no taxonomy supplied",
        decontam="no negative controls",
        uncross2="no index design",
    )
    menu = defaultdict(list)
    reasons = {}
    for r in levels:
        if r["tier"] == "main":
            key = r["workflow"], r["setting"]
            menu[key].append(r["value"])
            reasons[key] = r["reason"]
    workflows = list(dict.fromkeys(r["workflow"] for r in design))

    def cell(w, step):
        if w not in workflows:
            return "not varied: workflow not selected"
        values = menu.get((w, step), [])
        if not values:
            return "not varied: " + missing.get(step, "not applicable")
        if len(values) > 1:
            return " / ".join(values)
        reason = reasons[w, step]
        if reason.startswith("not varied:"):
            return f"{values[0]} ({reason})"
        why = "baseline only" if options.get("baseline_only") else "one eligible level"
        return f"{values[0]} (not varied: {why})"

    steps = sorted(set(missing) | {k for _, k in menu})
    coverage = [dict(step=k, **{w: cell(w, k) for w in names}) for k in steps]
    totals = []
    for w in workflows:
        rows = [r for r in design if r["workflow"] == w]
        n = len(rows)
        overlap = sum(bool(r["comparison"]) and r["role"] == "choice" for r in rows)
        native = len({native_key(r) for r in rows})
        # A transparent planning budget, independent of hardware and of run timing.
        seconds = math.ceil(native * (10 + reads / 10000) + n * 2)
        totals.append(
            dict(
                workflow=w,
                mixed=sum(r["role"] == "choice" for r in rows),
                standard=1,
                alternatives=sum(r["comparison"] not in ("", "standard") for r in rows),
                reused=overlap,
                halves=sum(r["role"].startswith("half") for r in rows),
                stress=sum(r["role"] == "stress" for r in rows),
                planned=n,
                native_reused=n - native,
                estimated_seconds=seconds,
                seed=options["seed"],
            )
        )
        print(
            f"{w}: {n} runs, {overlap} shared between comparisons and mixed set, "
            f"{n - native} native results reused, estimated {seconds}s.",
            file=sys.stderr,
        )
    print(
        f"Planned: {len(design)} runs. Rough serial estimate: "
        f"{sum(r['estimated_seconds'] for r in totals)}s "
        "(budget of 10s + 1s/10k fragments per native run, 2s per output, uncalibrated).",
        file=sys.stderr,
    )
    return dict(coverage=coverage, workflow_plan=totals)
