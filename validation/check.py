"""Explicit local checks on primer-free reads. Never invoked by PROBE."""

import argparse
import json
import random
from contextlib import ExitStack
from html import escape
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

if __package__:
    from .scoring import damage, noise, typical_length
else:
    from scoring import damage, noise, typical_length

from probe_sequencing import amplicons, joint, reads, spread, tables, workflows


def change(row, run, role="choice", **settings):
    config = json.loads(row["configuration"])
    for k, v in settings.items():
        config[k][1] = v
    return dict(row, run=run, role=role, configuration=json.dumps(config))


def clean(x):
    return {k: n for k, n in x.items() if k not in spread.RESERVED and n}


def compare(args, opts, libs, inventory, base):
    duplicate = args.check == "identical"
    if duplicate:
        configs = [dict(label=k) for k in ("first", "second")]
        plan = [change(base, c["label"]) for c in configs]
    else:
        cuts = [tuple(map(int, x.split(":"))) for x in args.cuts]
        if (
            not libs[0]["Fastq2"]
            or len(cuts) < 3
            or any(len(c) != 2 or min(c) < 50 for c in cuts)
            or any(
                sum(a) <= sum(b) or a[0] < b[0] or a[1] < b[1]
                for a, b in zip(cuts, cuts[1:])
            )
        ):
            raise ValueError(
                "Give at least three decreasing paired cuts. End below 12 bases of typical overlap."
            )
        configs = [
            dict(truncation=cut, max_ee=ee)
            for cut, ee in product(args.cuts, ("2:2", "2:5"))
        ]
        plan = [change(base, str(i), **c) for i, c in enumerate(configs)]
    tables.write_rows(args.output / "plan.tsv", plan)
    matrices, _, _, errors = workflows.execute(
        libs, plan, dict(opts, damage_check=not duplicate), inventory, {}
    )
    if errors:
        raise ValueError(f"Incomplete check. Failed runs {errors}")
    retained = [
        sum(sum(clean(x).values()) for x in matrices[r["run"]]["final"].values())
        for r in plan
    ]
    records = [
        dict(run=r["run"], **c, retained=n) for r, c, n in zip(plan, configs, retained)
    ]
    if not duplicate:
        typical = typical_length(
            clean(x) for r in plan[:2] for x in matrices[r["run"]]["final"].values()
        )
        overlaps = [sum(c) - typical if typical else "" for c in cuts]
        for i, r in enumerate(records):
            r.update(typical_length=typical or "", overlap=overlaps[i // 2])
    tables.write_rows(args.output / "retention.tsv", records)
    if not duplicate and not typical:
        return [
            dict(
                workflow=base["workflow"],
                status="unavailable",
                message="No retained reads at the longest cut to estimate merged length.",
            )
        ]
    if not amplicons.align_features(plan, matrices, {}):
        raise ValueError("No shared sequence window.")
    gram = np.zeros((len(plan), len(plan)))
    for lib in libs:
        rows = [clean(matrices[r["run"]]["final"][lib["Accession"]]) for r in plan]
        if duplicate and not all(rows):
            raise ValueError(
                "An empty sample prevents a complete comparison. See retention.tsv."
            )
        features = sorted(set().union(*rows))
        gram += joint.sample_grams(rows, features, [], "counts")[0] / len(libs)
    w = base["workflow"]
    shares = [
        r
        for r in workflows.partition(gram, {w: list(range(len(plan)))}, configs)
        if r["workflow"] == w
    ]
    tables.write_rows(args.output / "shares.tsv", shares)
    values = {r["source"]: r["variance"] for r in shares}
    if duplicate:
        passed = values["label"] == 0
        message = (
            "Duplicate labels contributed zero variance (0% by convention for an invariant check)."
            if passed
            else "Duplicate labels changed counts."
        )
    else:
        kept = np.mean(np.reshape(retained, (-1, 2)), axis=1).tolist()
        passed = damage(kept, overlaps, values["truncation"], values["max_ee"])
        message = (
            f"Typical merged length {typical} bases. Overlap by cut {overlaps}. "
            f"Mean retained fragments {kept}. Pass requires ≥90% loss below 12 bases of overlap and truncation ranked first."
        )
    return [dict(workflow=w, status="pass" if passed else "warn", message=message)]


def disjoint(lib, total, args, root):
    size = args.size or total // (args.sets + 1)
    size -= size % 2
    if size < 2 or size * (args.sets + 1) > total:
        raise ValueError(
            "Insufficient reads for all disjoint sets and the held-out split control."
        )
    selected = random.Random(args.seed).sample(range(total), size * (args.sets + 1))
    index = {pos: i // size for i, pos in enumerate(selected)}
    sets = []
    with ExitStack() as stack:
        streams = []
        for i in range(args.sets + 1):
            item = dict(lib)
            files = []
            for side in ("Fastq1", "Fastq2"):
                if not lib[side]:
                    continue
                path = root / f"{i}-{side}.fq"
                files.append(stack.enter_context(path.open("xb")))
                item[side] = str(path)
            streams.append(files)
            sets.append(item)
        for pos, pair in enumerate(
            reads.paired_records(lib["Fastq1"], lib["Fastq2"] or None)
        ):
            if pos in index:
                for out, (_, seq, q) in zip(streams[index[pos]], pair):
                    out.write(b"@%d\n%s\n+\n%s\n" % (pos, seq, q))
    return sets, size


def calibration(args, opts, lib, total, baselines, root):
    sets, size = disjoint(lib, total, args, root)
    plan = []
    for row in baselines:
        for pool in (
            ["independent", "pseudo", "pooled"]
            if row["workflow"] == "DADA2"
            else ["fixed"]
        ):
            run = row["workflow"] + "-" + pool
            plan.append(change(row, run, **({"pool": pool} if pool != "fixed" else {})))
    tables.write_rows(args.output / "plan.tsv", plan)
    matrix, design, errors = {}, [], {}
    for i, item in enumerate(sets):
        rows = (
            [dict(r, run=f"{r['run']}-{i}") for r in plan]
            if i
            else [
                dict(r, role=h, run=r["run"] + "-" + h)
                for r in plan
                for h in ("half1", "half2")
            ]
        )
        data, _, _, failed = workflows.execute(
            [item],
            rows,
            dict(opts, no_workflow_splits=bool(i)),
            [dict(sample=lib["Accession"], available=size)],
            {},
        )
        matrix.update(data)
        errors.update(failed)
        design.extend(rows)
    if not amplicons.align_features(design, matrix, {}):
        raise ValueError(f"No common sequence window. Check errors {errors}")
    results = []
    for row in plan:
        run = row["run"]
        keys = [run + "-" + str(i) for i in [*range(1, len(sets)), "half1", "half2"]]
        profiles = [
            clean(matrix[k]["final"][lib["Accession"]]) if k in matrix else {}
            for k in keys
        ]
        features = sorted(set().union(*profiles))
        x = joint.vectors(profiles, features, "counts")
        reason = next(
            (
                errors.get(k, "Empty result in " + k)
                for k, p in zip(keys, profiles)
                if not p
            ),
            "",
        )
        for metric in ("counts", "composition"):
            score = (
                dict(real_noise="", estimate="", ratio="", status="unavailable")
                if reason
                else noise(x[:-2], x[-2:], metric)
            )
            results.append(
                dict(
                    workflow=row["workflow"],
                    pool=run.split("-")[-1],
                    outcome=metric,
                    sample=lib["Accession"],
                    sets=args.sets,
                    size=size,
                    seed=args.seed,
                    **score,
                    message=reason
                    or ("No observed variation." if score["ratio"] == "" else ""),
                )
            )
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("check", choices=["identical", "damage", "noise"])
    parser.add_argument("folder", type=Path)
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("--amplicon-length", type=int)
    parser.add_argument("--cuts", nargs="+", default=[])
    parser.add_argument("--sets", type=int, default=10)
    parser.add_argument("--size", type=int)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--only", nargs="+", choices=workflows.NAMES[:-1])
    args = parser.parse_args()
    folder = args.folder.resolve(strict=True)
    if (
        args.output.resolve().is_relative_to(folder)
        or (folder / "primers.tsv").exists()
    ):
        parser.error(
            "Use primer-free inputs and a new output folder outside the inputs."
        )
    if (
        args.sets < 10
        or args.threads < 1
        or (args.size is not None and (args.size < 2 or args.size % 2))
    ):
        parser.error("Use at least ten sets, positive threads and an even set size.")
    selected = args.only or (
        ["DADA2"] if args.check != "noise" else list(workflows.NAMES[:3])
    )
    if (args.check == "damage" and selected != ["DADA2"]) or (
        args.check == "identical" and len(selected) != 1
    ):
        parser.error("Damage requires DADA2. Identical requires one workflow.")
    opts = dict(
        amplicon_length=args.amplicon_length,
        threads=args.threads,
        seed=args.seed,
        baseline_only=True,
        no_workflow_splits=True,
        max_pipelines=360,
        study_folder=folder,
        only=selected,
        dada2="DADA2" in selected,
        vsearch=bool({"UNOISE", "OTU"}.intersection(selected)),
        swarm="Swarm" in selected,
        mothur="mothur" in selected,
    )
    inventory = []
    libs, plan, _, _ = workflows.plan(folder, opts, inventory)
    if args.check == "noise" and len(libs) != 1:
        parser.error("Use a folder containing just one deep sample.")
    args.output.mkdir(parents=True)
    with TemporaryDirectory() as tmp:
        if args.check == "noise":
            rows = calibration(
                args, opts, libs[0], inventory[0]["available"], plan, Path(tmp)
            )
        else:
            rows = compare(args, opts, libs, inventory, plan[0])
    tables.write_rows(args.output / (args.check + "_validation.tsv"), rows)
    with tables.output(args.output / "report.html") as f:
        f.write(
            '<meta charset="utf-8"><title>PROBE validation</title><h1>PROBE validation</h1>'
        )
        for r in rows:
            f.write(
                "<p>"
                + ("Warning · " if r["status"] != "pass" else "Pass · ")
                + escape(
                    " · ".join(
                        f"{k} = {v}" for k, v in r.items() if k != "status" and v != ""
                    )
                )
                + "</p>"
            )
    return int(any(r["status"] != "pass" for r in rows))


if __name__ == "__main__":
    raise SystemExit(main())
