"""A separate, paired-read diagnostic against the saved standard DADA2 result."""

import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from . import (
    cleanup,
    pipelines,
    preparation,
    reads,
    reports,
    spread,
    swaps,
    tables,
    tools,
    workflows,
)


def early_merge(folder, inputs, cfg, opts):
    libs = (
        preparation.trim(inputs, folder, opts["threads"], cfg["primers"])
        if "primers" in cfg
        else list(reads.inventory(inputs))
    )
    runs = inputs / "sequencing_runs.tsv"
    batches = (
        {r["sample"]: r["sequencing_run"] for r in tables.rows(runs)}
        if runs.is_file()
        else {}
    )
    for lib in libs:
        if not lib["Fastq2"]:
            raise ValueError("Merge order requires paired FASTQs.")
        lib["batch"] = batches.get(lib["Accession"], "single")
    filtered = []
    for i, group in enumerate(swaps.batches(libs)):
        batch = folder / f"batch{i}"
        batch.mkdir()
        path = workflows.dada_batch(group, cfg, opts, batch, None, filter_only=True)
        kept = {
            r["RunAccession"]: int(r["reads.out"])
            for r in tables.rows(path / "summary.csv")
        }
        for j, lib in enumerate(group, 1):
            if kept[lib["Accession"]]:
                filtered.append(
                    dict(
                        lib,
                        Fastq1=path / f"{j}_F.fastq.gz",
                        Fastq2=path / f"{j}_R.fastq.gz",
                    )
                )
    swaps.prepare_reads(folder, filtered, "DADA2", cfg, opts)
    paths = {}
    for i, lib in enumerate(filtered):
        path = workflows.screen_length(folder / f"merged{i}.fq", cfg)
        if path.stat().st_size:
            paths[lib["Accession"]] = path
    counts = {r["Accession"]: Counter() for r in libs}
    if paths:
        source = folder / "denoised"
        source.mkdir()
        swaps.infer_single(
            source, [r for r in filtered if r["Accession"] in paths], paths, cfg, opts
        )
        method = cfg["chimera"]
        if method == "by_pool":
            method = "pooled" if cfg["pool"] == "pooled" else "consensus"
        if method != "none":
            clean = folder / "screened"
            clean.mkdir()
            swaps.chimera(
                clean,
                source,
                method,
                dict(opts, min_fold=cfg.get("min_fold", "default")),
            )
            source = clean
        counts.update(swaps.load_counts(source))
    return cleanup.apply(counts, libs, cfg, opts)[0]


def compare(directory, inputs, output):
    directory, inputs, output = (Path(p).resolve() for p in (directory, inputs, output))
    if output.is_relative_to(directory) or output.is_relative_to(inputs):
        raise ValueError("Choose a new folder outside the report and its inputs.")
    reports.verify(directory)
    lock = pipelines.check_products(directory)
    opts = lock["options"]
    if (
        not opts.get("workflows")
        or not opts.get("amplicon_length")
        or not (directory / "sampling.tsv").is_file()
    ):
        raise ValueError("Use a verified paired FASTQ workflow report.")
    if pipelines.inventory({"inputs": inputs}) != lock["inputs"]:
        raise ValueError("Original FASTQ inputs do not match the verified run.")
    candidates = [
        r
        for r in tables.rows(directory / "design.tsv")
        if r.get("workflow") == "DADA2"
        and r.get("baseline") == "True"
        and r["role"] in ("choice", "matched")
    ]
    if len(candidates) != 1:
        raise ValueError("A single standard DADA2 pipeline is required.")
    row = candidates[0]
    run = row["run"]
    if not any(
        r["run"] == run and r["status"] == "finished"
        for r in tables.rows(directory / "run_status.tsv")
    ):
        raise ValueError("The standard DADA2 pipeline did not finish.")
    cfg = {k: v[1] for k, v in json.loads(row["configuration"]).items()}
    if "shared_regions.tsv" not in lock["products"]:
        raise ValueError("The report needs a shared sequence region.")
    regions = {
        (int(r["start"]) - 1, int(r["end"]))
        for r in tables.rows(directory / "shared_regions.tsv")
    }
    if len(regions) != 1:
        raise ValueError("A single shared sequence region is required.")
    window = regions.pop()
    baseline = defaultdict(Counter)
    for r in tables.rows(directory / "counts.tsv"):
        if (
            r["run"] == run
            and r["stage"] == "final"
            and r["feature"] not in spread.RESERVED
            and int(r["count"])
        ):
            baseline[r["sample"]][r["feature"]] += int(r["count"])
    if not baseline:
        raise ValueError("No comparable standard counts.")
    with tools.workdir(output) as root:
        with TemporaryDirectory(dir=root) as tmp:
            early = early_merge(Path(tmp), inputs, cfg, dict(opts, study_folder=inputs))
        rows = []
        changes = []
        for s, a in sorted(baseline.items()):
            comparable = Counter(
                {
                    seq: n
                    for seq, n in early[s].items()
                    if n
                    and len(seq) >= window[1]
                    and not set(seq[window[0] : window[1]].upper()) - set("ACGT")
                }
            )
            b = swaps.project({s: comparable}, *window)[s] if comparable else Counter()
            na, nb = sum(a.values()), sum(b.values())
            features = sorted(a.keys() | b.keys())
            rows.append(
                dict(
                    dataset=row["dataset"],
                    standard=run,
                    sample=s,
                    status="compared" if nb else "can't be compared",
                    reads_merge_after=na,
                    reads_merge_before=nb,
                    features_after=len(a),
                    features_before=len(b),
                    only_after=len(a.keys() - b.keys()),
                    only_before=len(b.keys() - a.keys()),
                    change_pct=50
                    * math.fsum(abs(a[f] / na - b[f] / nb) for f in features)
                    if nb
                    else "",
                )
            )
            changes.extend(
                dict(
                    sample=s,
                    feature=f,
                    merge_after=a[f],
                    merge_before=b[f],
                    difference=b[f] - a[f],
                )
                for f in features
            )
        tables.write_rows(root / "merge_order.tsv", rows)
        tables.write_rows(root / "merge_order_counts.tsv", changes)
        (root / "context.json").write_text(
            json.dumps(
                dict(
                    standard=run,
                    configuration=cfg,
                    seed=opts["seed"],
                    input_lock=reads.fingerprint(directory / "run.lock.json"),
                    start=window[0] + 1,
                    end=window[1],
                    early_merge="VSEARCH on filtered pairs, min overlap 10, max differences 10, then single-end DADA2",
                    interpretation="Diagnostic only. Merger and quality model also differ.",
                ),
                indent=2,
            )
        )
    return dict(
        output=str(root),
        samples=len(rows),
        compared=sum(r["status"] == "compared" for r in rows),
    )
