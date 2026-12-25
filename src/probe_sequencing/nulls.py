"""Random, block-preserving comparisons using only final observed counts."""

import hashlib
import math
import os
import random
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack, contextmanager
from importlib.resources import as_file
from threading import Lock

from . import aldex, pipelines, reports, spread, study, tables, tools

NOTE = (
    "Random labels introduce no real group difference. Under a calibrated complete null, "
    "at a 5% BH cutoff about 5% of splits or fewer should produce any finding. "
    "0% does not show that a pipeline can detect real differences. "
    "Splits overlap, so this is a diagnostic, not an exact error rate. Percentages and means "
    "use successful tests only. A blank means no successful tests."
)


def note(options, blocks):
    if not blocks:
        return NOTE
    unit = options.get("block_name", "sampling unit")
    return (
        NOTE
        + f" Samples from the same {unit} stay together, but the test treats samples as independent."
    )


def splits(samples, blocks, requested, seed):
    """Sample unique ranks without enumerating the partitions or their mirror images."""
    units = defaultdict(list)
    for s in sorted(samples):
        units[blocks.get(s, s)].append(s)
    groups = list(units.values())
    n = len(samples)
    if n < 4:
        raise ValueError(
            "Random splits need at least four samples in the selected group."
        )
    omitted = [None] if n % 2 == 0 else [g[0] for g in groups if len(g) == 1]
    if not omitted:
        raise ValueError("Cannot omit one sample without breaking a block.")
    # After omitting a singleton, anchor the largest block in the first half.
    groups.sort(key=len, reverse=True)
    sizes = [len(g) for g in groups[: len(groups) - n % 2]]
    target = n // 2 - sizes[0]
    equal = len(set(sizes)) == 1
    ways = [{} for _ in range(len(sizes) + 1)]
    ways[-1][0] = 1
    if not equal:
        for i in range(len(sizes) - 1, 0, -1):
            ways[i] = ways[i + 1].copy()
            for t, count in ways[i + 1].items():
                if t + sizes[i] <= target:
                    ways[i][t + sizes[i]] = ways[i].get(t + sizes[i], 0) + count

    def count(i, left):
        if left < 0:
            return 0
        if equal:
            return 0 if left % sizes[0] else math.comb(len(sizes) - i, left // sizes[0])
        return ways[i].get(left, 0)

    per = count(1, target)
    total = len(omitted) * per
    if not total:
        raise ValueError("No equal split keeps the biological blocks together.")
    rng = random.Random(seed)
    swaps = {}
    result = []
    for j in range(min(requested, total)):
        # Sparse Fisher-Yates also works when the number of splits exceeds sys.maxsize.
        k = rng.randrange(j, total)
        rank = swaps.get(k, k)
        swaps[k] = swaps.get(j, j)
        skip, rank = divmod(rank, per)
        ordered = [g for g in groups if g[0] != omitted[skip]]
        first = set(ordered[0])
        left = target
        for i in range(1, len(ordered)):
            choices = count(i + 1, left - sizes[i])
            if rank < choices:
                first.update(ordered[i])
                left -= sizes[i]
            else:
                rank -= choices
        result.append(
            {
                s: "A" if s in first else "B"
                for s in sorted(samples)
                if s != omitted[skip]
            }
        )
    return result


@contextmanager
def session():
    """Reuse a private R interpreter, preserving the ordinary bridge and TSV parser."""
    with ExitStack() as stack:
        proc = None

        def fit(args, folder):
            nonlocal proc
            if proc is None:
                script, bridge = (
                    stack.enter_context(as_file(tools.asset(name))).resolve()
                    for name in ("aldex_splits.R", "aldex_bridge.R")
                )
                env = os.environ.copy()
                if getattr(sys, "frozen", False):
                    env["LD_LIBRARY_PATH"] = env.get("LD_LIBRARY_PATH_ORIG", "")
                proc = stack.enter_context(
                    subprocess.Popen(
                        ["Rscript", "--vanilla", str(script), *args, str(bridge)],
                        stdin=subprocess.PIPE,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.STDOUT,
                        text=True,
                        encoding="utf-8",
                        errors="replace",
                        env=env,
                    )
                )
            print(folder, file=proc.stdin, flush=True)
            for line in proc.stdout:
                if line.strip() == "PROBE_SPLIT_OK":
                    return subprocess.CompletedProcess(proc.args, 0, stderr="")
                if line.strip() == "PROBE_SPLIT_FAILED":
                    # Preserve the standalone diagnostic on failed fits.
                    return aldex.call(args, folder)
            raise RuntimeError(
                "The ALDEx3 split worker stopped before returning a result."
            )

        token = aldex.split_runner.set(fit)
        try:
            yield
        finally:
            aldex.split_runner.reset(token)
            if proc is not None:
                proc.stdin.close()


def count_findings(features, names, values, assignment, options):
    try:
        results, _, _ = aldex.compare(
            features,
            names,
            values,
            assignment,
            "A",
            "B",
            None,
            options["da_draws"],
            options["gamma"],
            options["seed"],
        )
        valid = [
            r["p_adj_bh"]
            for r in results
            if r["p_adj_bh"] != "" and r["mean_log2_effect"] != ""
        ]
        if not valid:
            raise ValueError("No estimable tests")
        return sum(p < 0.05 for p in valid), ""
    except ValueError as exc:
        return None, str(exc)[:300]


def run_tests(rows, plan, matrices, options):
    """Assign each distinct table and split to exactly one pipeline before parallel work."""
    owners, jobs, keys = {}, defaultdict(list), defaultdict(list)
    selected = sorted(set().union(*plan))
    for row in rows:
        run = row["run"]
        data = matrices[run]["final"]
        signatures = {}
        for s in selected:
            counts = sorted(
                (f, v) for f, v in data[s].items() if v and f not in spread.RESERVED
            )
            if any(not float(v).is_integer() for _, v in counts):
                raise ValueError("ALDEx3 requires observed integer counts")
            signatures[s] = hashlib.sha256(repr(counts).encode()).digest()
        for i, assignment in enumerate(plan):
            digest = hashlib.sha256(
                b"".join(signatures[s] for s in assignment)
            ).digest()
            key = i, digest
            if key not in owners:
                owners[key] = run
                jobs[run].append(i)
            keys[run].append((owners[key], i))

    workers = min(options.get("threads", 1), len(jobs))
    total = len(owners)
    start = time.perf_counter()
    lock = Lock()
    completed = 0
    pilot = min(total, 3)
    warm = []

    def worker(runs):
        nonlocal completed
        results = {}
        with session():
            for run in runs:
                data = matrices[run]["final"]
                previous = None
                for i in jobs[run]:
                    assignment = plan[i]
                    names = list(assignment)
                    before = time.perf_counter()
                    if previous != names:
                        previous = names
                        features = sorted(
                            {
                                f
                                for s in names
                                for f, v in data[s].items()
                                if v and f not in spread.RESERVED
                            }
                        )
                        values = tuple(
                            tuple(data[s].get(f, 0) for s in names) for f in features
                        )
                    results[run, i] = count_findings(
                        features, names, values, assignment, options
                    )
                    with lock:
                        if completed >= pilot:
                            continue
                        if len(results) > 1:
                            warm.append(time.perf_counter() - before)
                        completed += 1
                        if completed == pilot:
                            elapsed = time.perf_counter() - start
                            rate = (
                                sum(warm) / len(warm) / workers
                                if warm
                                else elapsed / completed
                            )
                            print(
                                f"Estimated total time for split fits in this dataset: {elapsed + (total - completed) * rate:.1f} s "
                                f"({completed} of {total} unique tests timed, {workers} worker{'s' if workers != 1 else ''}).",
                                file=sys.stderr,
                                flush=True,
                            )
        return results

    runs = list(jobs)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        batches = pool.map(worker, [runs[i::workers] for i in range(workers)])
        fits = {key: value for batch in batches for key, value in batch.items()}
    return {run: [fits[key] for key in order] for run, order in keys.items()}


def evaluate(design, status, matrices, blocks, labels, options):
    requested, group = options["null_splits"], options.get("null_group")
    if bool(labels) != bool(group):
        raise ValueError("Supply --null-group NAME exactly when groups.tsv is present.")
    plans = {}
    tests = 0
    for d, rows in study.main_runs(design, status).items():
        names = set(matrices[rows[0]["run"]]["final"])
        if any(matrices[r["run"]]["final"].keys() != names for r in rows):
            raise ValueError(
                f"{d} requires the same samples in each finished main run."
            )
        if any(r.get("units") == "estimated_counts" for r in rows):
            raise ValueError("ALDEx3 requires observed integer counts")
        if labels:
            lookup = {}
            for r in labels:
                if r["dataset"] == d:
                    if r["sample"] in lookup or not r["group"]:
                        raise ValueError("Use one nonempty group per sample.")
                    lookup[r["sample"]] = r["group"]
            if lookup.keys() != names or group not in lookup.values():
                raise ValueError(f"Check --null-group and group assignments for {d}.")
            names = {s for s in names if lookup[s] == group}
        plan = splits(
            names, {s: blocks.get((d, s), s) for s in names}, requested, options["seed"]
        )
        plans[d] = rows, plan
        tests += len(rows) * len(plan)
    if not tests:
        raise ValueError("No finished main pipelines for the random split check.")
    print(
        f"Random splits · {tests} ALDEx3 tests before reuse",
        file=sys.stderr,
        flush=True,
    )
    out = defaultdict(list)
    for d, (rows, plan) in plans.items():
        count = len(plan)
        message = f"{d} · {group or 'All samples'} · {count} distinct splits × {len(rows)} main pipelines."
        if count < requested:
            message += (
                f" Only {count} of {requested} requested splits exist. All were used."
            )
        print(message, file=sys.stderr, flush=True)
        out["null_plan"].append(
            dict(dataset=d, group=group or "All samples", message=message)
        )
        for i, assignment in enumerate(plan, 1):
            out["null_assignments"].extend(
                dict(dataset=d, split=i, sample=s, arm=a) for s, a in assignment.items()
            )
        results = run_tests(rows, plan, matrices, options)
        for row in rows:
            run = row["run"]
            hits = []
            for i, (n, reason) in enumerate(results[run], 1):
                if n is not None:
                    hits.append(n)
                else:
                    out["null_failures"].append(
                        dict(dataset=d, run=run, split=i, reason=reason)
                    )
            positive = sum(n > 0 for n in hits)
            out["null_splits"].append(
                dict(
                    run=run,
                    splits=count,
                    splits_with_a_finding=positive,
                    percent=100 * positive / len(hits) if hits else "",
                    mean_false_findings=sum(hits) / len(hits) if hits else "",
                    failed_tests=count - len(hits),
                )
            )
    return dict(out)


def saved(root, output, requested, group, threads=1, block_name=None):
    reports.verify(root)
    lock = pipelines.check_products(root)
    opts = dict(
        lock["options"], null_splits=requested, null_group=group, threads=threads
    )
    if block_name:
        opts["block_name"] = block_name
    if "counts.tsv" not in lock["products"] or "run_status.tsv" not in lock["products"]:
        raise ValueError("This report has no saved final counts to test.")
    if opts.get("workflows") and "taxon_profiles.tsv" not in lock["products"]:
        raise ValueError(
            "No comparable main feature profiles are available for the random split check."
        )
    if (
        "inputs/groups.tsv" in lock["inputs"]
        and "study_groups.tsv" not in lock["products"]
    ):
        raise ValueError(
            "This older report lacks group assignments. Use the original groups.tsv with imported final counts."
        )

    def read(name):
        return list(tables.rows(root / name)) if name in lock["products"] else []

    design, status = read("design.tsv"), read("run_status.tsv")
    blocks = {(r["dataset"], r["sample"]): r["block"] for r in read("blocks.tsv")}
    selected = {
        r["run"] for rows in study.main_runs(design, status).values() for r in rows
    }
    matrices = {}
    for r in tables.rows(root / "counts.tsv"):
        if r["stage"] == "final" and r["run"] in selected:
            data = matrices.setdefault(r["run"], {"final": {}})["final"]
            data.setdefault(r["sample"], {})[r["feature"]] = float(r["count"])
    with tools.workdir(output) as dest:
        env = aldex.runtime()
        results = evaluate(
            design, status, matrices, blocks, read("study_groups.tsv"), opts
        )
        plans = results["null_plan"]
        return reports.save(
            dest,
            "null-check",
            "Random split check",
            dict(requested=requested, group=group or "All samples"),
            {"null_splits": results.pop("null_splits"), **results},
            [r["message"] for r in plans] + [note(opts, blocks)],
            dict(**opts, aldex=env, counts_sha256=lock["products"]["counts.tsv"]),
        )
