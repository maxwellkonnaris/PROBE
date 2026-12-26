"""Predeclared, workflow-specific amplicon experiments."""

import json
import math
import subprocess
import sys
import time
from collections import Counter
from importlib.resources import as_file
from itertools import combinations, product
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from . import reads, tables, tools

DADA = "https://benjjneb.github.io/dada2/tutorial.html"
VSEARCH = "https://manpages.debian.org/testing/vsearch/vsearch.1.en.html"


NAMES = ("DADA2", "UNOISE", "OTU", "Swarm", "mothur", "Deblur")


def selection(only, dada2, vsearch, swarm, mothur, deblur):
    if only is not None:
        lookup = {w.lower(): w for w in NAMES}
        if not only or any(w.lower() not in lookup for w in only):
            raise ValueError("Choose --only from " + ", ".join(NAMES))
        chosen = {lookup[w.lower()] for w in only}
    else:
        chosen = {
            w
            for w, enabled in zip(
                NAMES, (dada2, vsearch, vsearch, swarm, mothur, deblur)
            )
            if enabled
        }
        if not chosen or swarm or mothur or deblur:
            chosen.update(NAMES[:3])
    selected = [w for w in NAMES if w in chosen]
    skipped = [w for w in NAMES if w not in chosen]
    print(
        "Selected workflows: "
        + ", ".join(selected)
        + ". Skipped: "
        + (", ".join(skipped) or "none")
        + ".",
        file=sys.stderr,
        flush=True,
    )
    return selected


def progress(design):
    start = time.monotonic()
    total = len(design)
    for done, row in enumerate(design, 1):
        yield row
        remaining = round((time.monotonic() - start) * (total - done) / done)
        print(
            f"{done}/{total} runs finished · {row['workflow']} {row['run']} · estimated time left {remaining // 60}m {remaining % 60:02d}s",
            file=sys.stderr,
            flush=True,
        )


def defaults(paired):
    # First level of each setting is the baseline. Never infer a cut from an outcome.
    common = {
        "max_ee": (["1"], "Expected-error limit for discovering centroids."),
        "mapping_input": (
            ["merged", "filtered"] if paired else ["raw", "filtered"],
            "Recruit before filtering or use only the filtered discovery reads.",
        ),
        "assignment_search": (
            ["best"],
            "Exhaustive search, one highest-identity match per query.",
        ),
    }
    if paired:
        common.update(
            min_overlap=(["10"], "VSEARCH default. Review for short overlaps."),
            max_diffs=(
                ["10", "5"],
                "VSEARCH default and stricter USEARCH merge limit.",
            ),
        )
    return {
        "DADA2": {
            "detect_singletons": (["off"], "DADA2 default singleton detection."),
            "omega_a": (["1e-40"], "DADA2 default abundance threshold."),
            "truncation": (
                ["0:0" if paired else "0"],
                "No fixed cut without a study-specific quality review. Truncate at Q2.",
            ),
            "max_ee": (
                ["2:2", "2:5"] if paired else ["2", "1"],
                "Tutorial starting point and reverse relaxation or stricter single-read filter.",
            ),
            "pool": (
                ["independent", "pseudo", "pooled"],
                "Compare documented levels of sharing across samples.",
            ),
            "chimera": (
                ["consensus", "pooled"],
                "DADA2 tutorial consensus removal and documented pooled alternative.",
            ),
        },
        "UNOISE": {
            **common,
            "minsize": (["8", "4"], "Minimum abundance for centroid discovery."),
            "assignment_identity": (
                ["0.97"],
                "PROBE recruitment threshold after centroid discovery.",
            ),
            "alpha": (["2"], "VSEARCH UNOISE default abundance skew."),
            "chimera": (["uchime3_denovo"], "Post-denoising chimera check for UNOISE."),
        },
        "OTU": {
            **common,
            "identity": (
                ["0.97", "0.99"],
                "Conventional 97% clusters and a finer 99% comparison.",
            ),
            "singletons": (
                ["remove"],
                "Remove singletons during centroid discovery.",
            ),
            "chimera": (
                ["uchime_denovo"],
                "De novo chimera check on abundance-labelled centroids.",
            ),
        },
    }


def validate(key, value, paired, stress):
    choices = {
        "pool": ("independent", "pseudo", "pooled"),
        "fastidious": ("on", "off"),
        "detect_singletons": ("off", "on"),
        "omega_a": ("1e-40", "1e-20"),
        "assignment_search": ("best", "first"),
        "mapping_input": ("merged", "raw", "filtered"),
        "singletons": ("keep", "remove"),
        "chimera": (
            "consensus",
            "pooled",
            "per-sample",
            "uchime_denovo",
            "uchime3_denovo",
        ),
    }
    if key in choices:
        if value not in choices[key] and not (
            stress and key == "chimera" and value == "none"
        ):
            raise ValueError(f"Invalid {key}: {value}")
        return value
    parts = value.split(":")
    expected = 2 if paired and key in ("truncation", "max_ee") else 1
    if len(parts) != expected:
        raise ValueError(f"Check mate values for {key}: {value}")
    result = []
    for p in parts:
        x = float(p)
        if (
            not math.isfinite(x)
            or x < 0
            or (not x and key not in ("truncation", "max_diffs"))
        ):
            raise ValueError(f"Invalid {key}: {value}")
        if (
            key not in ("max_ee", "alpha", "identity", "assignment_identity")
            and not x.is_integer()
        ):
            raise ValueError(f"Expected integer {key}")
        if (key in ("identity", "assignment_identity") and x > 1) or (
            key == "min_overlap" and x < 5
        ):
            raise ValueError(f"Invalid {key}: {value}")
        result.append(str(int(x)) if x.is_integer() else str(x))
    return ":".join(result)


def plan(folder, options, inventory, libs=None):
    libs = list(reads.inventory(folder)) if libs is None else libs
    paired = bool(libs[0]["Fastq2"])
    longest = options["amplicon_length"]
    forward_only = options.get("deblur") and not any(
        options.get(k) for k in ("dada2", "vsearch", "swarm", "mothur")
    )
    if paired and not forward_only and (not longest or longest < 1):
        raise ValueError(
            "Supply --amplicon-length for the longest expected primer-free insert, including biological length variation."
        )
    if longest and not paired:
        raise ValueError("Omit --amplicon-length for single-end workflows.")
    batches = {}
    if (folder / "sequencing_runs.tsv").exists():
        for r in tables.rows(
            folder / "sequencing_runs.tsv", ["sample", "sequencing_run"]
        ):
            if r["sample"] in batches or not r["sequencing_run"].strip():
                raise ValueError(
                    "Use one sequencing_run per sample in sequencing_runs.tsv"
                )
            batches[r["sample"]] = r["sequencing_run"]
        if set(batches) != {lib["Accession"] for lib in libs}:
            raise ValueError("sequencing_runs.tsv must match all FASTQ samples")
    for lib in libs:
        lib["batch"] = batches.get(lib["Accession"], "single-run assumption")
    if (folder / "choices.tsv").exists():
        raise ValueError(
            "Use workflows.tsv for workflow-specific settings. Keep legacy choices.tsv in a separate input folder."
        )
    if any((folder / f).exists() for f in ("reference.tsv", "databases", "truth.tsv")):
        raise ValueError(
            "Use imported workflow counts and feature_map.tsv for reference or truth comparisons."
        )
    lengths = []
    cuts = [0, 0] if paired else [0]
    quality = []
    suggested = []
    lengths_by_mate = []
    for lib in libs:
        if bool(lib["Fastq2"]) != paired:
            raise ValueError("Separate paired and single-end libraries.")
        sizes = Counter()
        scores = [set() for _ in cuts]
        bins = [Counter() for _ in cuts]
        bases = [Counter() for _ in cuts]
        for pair in reads.paired_records(lib["Fastq1"], lib["Fastq2"] or None):
            sizes[tuple(len(r[1]) for r in pair)] += 1
            for side, (_, _, q) in enumerate(pair):
                scores[side].update(q)
                for i in range(0, len(q), 10):
                    chunk = q[i : i + 10]
                    bins[side][i] += sum(chunk) - 33 * len(chunk)
                    bases[side][i] += len(chunk)
        cuts = [0] * len(bins)
        for side, row in enumerate(bins):
            for pos, score in sorted(row.items()):
                mean = score / bases[side][pos]
                quality.append(
                    dict(
                        sample=lib["Accession"],
                        mate=side + 1,
                        start=pos + 1,
                        mean_q=round(mean, 3),
                        bases=bases[side][pos],
                    )
                )
                if pos >= 50 and mean < 25:
                    cuts[side] = min(cuts[side] or pos, pos)
        typical_lengths = []
        for side in range(len(cuts)):
            cumulative = 0
            for n in sorted({p[side] for p in sizes}):
                cumulative += sum(v for p, v in sizes.items() if p[side] == n)
                if cumulative * 2 >= sum(sizes.values()):
                    typical_lengths.append(n)
                    if not cuts[side]:
                        cuts[side] = max(50, n - 10)
                    break
        suggested.append(cuts)
        lengths_by_mate.append(typical_lengths)
        lengths.append(sizes)
        total = sum(sizes.values())
        inventory.append(
            dict(
                sample=lib["Accession"],
                sequencing_run=lib["batch"],
                quality_levels=":".join(str(len(q)) for q in scores),
                check_binning=any(len(q) <= 5 for q in scores),
                input_fragments=lib.get("raw_fragments", total),
                primers_removed="cutadapt"
                if "raw_fragments" in lib
                else "supplied primer-free",
                available=total,
                analyzed=total,
                sampled_out=0,
                seed=options["seed"],
            )
        )
    typical = [round(median(x[j] for x in suggested)) for j in range(len(cuts))]
    cap = [round(median(x[j] for x in lengths_by_mate)) for j in range(len(cuts))]
    for row, local in zip(inventory, suggested):
        row["suggested_cut"] = ":".join(map(str, local))
        row["typical_cut"] = ":".join(map(str, typical))
        row["early_decline"] = any(a + 20 <= b for a, b in zip(local, typical))
    enabled = defaults(paired)
    candidates = []
    for shift in (0, -10, 10, -20, 20):
        candidate = [n + shift for n in typical]
        if (
            any(x < 50 or x > limit for x, limit in zip(candidate, cap))
            or candidate == cap
        ):
            continue
        if paired and not forward_only and sum(candidate) < longest + 20:
            continue
        if any(
            not any(all(x <= n for x, n in zip(candidate, pair)) for pair in sizes)
            for sizes in lengths
        ):
            continue
        candidates.append(":".join(map(str, candidate)))
        if len(candidates) == 3:
            break
    enabled["DADA2"]["truncation"] = (
        candidates,
        "PROBE 16S sensitivity grid around the median library cut by mate. Shift 10 or 20 bases where read length and overlap permit.",
    )
    if not options["dada2"]:
        enabled.pop("DADA2")
    if not options["vsearch"]:
        enabled.pop("UNOISE")
        enabled.pop("OTU")
    from . import extra_workflows

    changes = {}
    stress = []
    extra_workflows.configure(
        options, paired, typical, folder, enabled, stress, lengths
    )
    only = options.get("only")
    if only:
        enabled = {k: v for k, v in enabled.items() if k in only}
    path = folder / "workflows.tsv"
    if path.exists():
        for r in tables.rows(
            path, ("workflow", "setting", "value", "reason", "source")
        ):
            w, k = r["workflow"], r["setting"]
            if only and w in NAMES and w not in only:
                continue
            if (
                w not in enabled
                or k not in enabled[w]
                or not r["reason"].strip()
                or not r["source"].strip()
            ):
                raise ValueError(
                    f"Check workflow, setting, source and reason for {w} / {k}"
                )
            tier = r.get("tier", "main")
            if w == "Deblur" and tier == "validation":
                tier = "main"
            if tier not in ("main", "stress"):
                raise ValueError("Use main or stress for tier")
            value = validate(k, r["value"], paired and w == "DADA2", tier == "stress")
            if (
                k == "chimera"
                and value != "none"
                and value.startswith("uchime") == (w == "DADA2")
            ):
                raise ValueError("Chimera setting belongs to another workflow")
            if k == "mapping_input" and value == ("raw" if paired else "merged"):
                raise ValueError("Use merged for paired input and raw for single reads")
            if tier == "main" and (
                (k == "assignment_search" and value == "first")
                or (k == "singletons" and value == "keep")
                or (k == "min_reads" and value == "1")
                or (k == "detect_singletons" and value == "on")
                or (k == "omega_a" and value == "1e-20")
                or (w in ("OTU", "UNOISE") and k == "max_ee" and value == "2")
            ):
                raise ValueError(f"Use tier stress for {w} / {k} = {value}")
            item = (value, r["reason"], r["source"])
            if tier == "stress":
                stress = [x for x in stress if (x[0], x[1], x[2][0]) != (w, k, value)]
                stress.append((w, k, item))
            else:
                changes.setdefault((w, k), []).append(item)
    if "DADA2" in enabled:
        zeros = "0:0" if paired else "0"
        if any(v[0] == zeros for v in changes.get(("DADA2", "truncation"), [])):
            raise ValueError(
                "Use tier stress for no fixed truncation in 16S workflows."
            )
        if not any(
            w == "DADA2" and k == "truncation" and item[0] == zeros
            for w, k, item in stress
        ):
            stress.append(
                (
                    "DADA2",
                    "truncation",
                    (zeros, "No fixed cut is a stress test for 16S.", DADA),
                )
            )
    for w, k, v, why in [
        ("DADA2", "detect_singletons", "on", "Permit singleton detection."),
        ("DADA2", "omega_a", "1e-20", "Relax the abundance threshold."),
        ("UNOISE", "max_ee", "2", "Relax filtering for centroid discovery."),
        ("OTU", "max_ee", "2", "Relax filtering for centroid discovery."),
        ("OTU", "singletons", "keep", "Retain singleton candidates during clustering."),
    ]:
        if w in enabled and not any((a, b, x[0]) == (w, k, v) for a, b, x in stress):
            stress.append((w, k, (v, why, DADA if w == "DADA2" else VSEARCH)))
    runs, levels = [], []
    for w, settings in enabled.items():
        menu = {}
        for k, (values, reason) in settings.items():
            items = changes.get(
                (w, k),
                [
                    (
                        v,
                        reason,
                        DADA
                        if w == "DADA2"
                        else "https://pmc.ncbi.nlm.nih.gov/articles/PMC5012273/"
                        if k == "identity"
                        else extra_workflows.SOURCES.get(w, VSEARCH),
                    )
                    for v in values
                ],
            )
            if not items:
                raise ValueError(
                    "No feasible 16S truncation with sufficient overlap. Check --amplicon-length or provide reviewed truncation values in workflows.tsv."
                )
            if options.get("baseline_only"):
                items = items[:1]
            menu[k] = [v for v, _, _ in items]
            if len(set(menu[k])) != len(items):
                raise ValueError(f"Duplicate {w} {k} level")
            for v, why, src in items:
                levels.append(
                    dict(
                        workflow=w,
                        setting=k,
                        value=v,
                        reason=why,
                        source=src,
                        tier="validation" if w == "Deblur" else "main",
                    )
                )
        if w != "Deblur" and (
            sum(r["role"] == "choice" for r in runs)
            + math.prod(map(len, menu.values()))
            > options["max_pipelines"]
        ):
            raise ValueError(
                "Complete workflow grid exceeds --max-pipelines. Narrow the settings or raise the limit. No subset was drawn."
            )
        baseline = {k: v[0] for k, v in menu.items()}
        plans = [
            (dict(zip(menu, values)), "stress" if w == "Deblur" else "choice")
            for values in product(*menu.values())
        ]
        for name, k, (v, why, src) in stress:
            if name == w and not options.get("baseline_only"):
                if v in menu[k]:
                    raise ValueError("Stress values must differ from main levels")
                levels.append(
                    dict(
                        workflow=w,
                        setting=k,
                        value=v,
                        reason=why,
                        source=src,
                        tier="stress",
                    )
                )
                plans.append(({**baseline, k: v}, "stress"))
        for config, role in plans:
            cuts = list(
                map(int, config.get("truncation", "0:0" if paired else "0").split(":"))
            )
            required = (
                20
                if w == "DADA2"
                else int(config.get("min_overlap", 10 if w == "Swarm" else 0))
            )
            if w == "Deblur":
                cuts[0] = int(config["trim_length"])
            for lib, sizes in zip(libs, lengths):

                def usable(pair):
                    if w == "Deblur":
                        return 50 <= cuts[0] <= pair[0]
                    kept = [c or n for c, n in zip(cuts, pair)]
                    return all(50 <= x <= n for x, n in zip(kept, pair)) and (
                        not paired or sum(kept) >= longest + required
                    )

                if not any(usable(pair) for pair in sizes):
                    raise ValueError(
                        f"{w} has no usable lengths for {lib['Accession']} at {cuts}. Check truncation and overlap ({required} bases)."
                    )
            run = f"W{len(runs) + 1:05d}"
            runs.append(
                dict(
                    run=run,
                    dataset=options.get("dataset_name", "Reads"),
                    background=run,
                    step="joint",
                    tool=w,
                    setting=run,
                    workflow=w,
                    role=role,
                    baseline=config == baseline and role == "choice",
                    reason="Deblur validation only"
                    if w == "Deblur"
                    else "See workflow_levels.tsv",
                    configuration=json.dumps(
                        {k: [w, v] for k, v in config.items()}, sort_keys=True
                    ),
                )
            )
    if not options.get("no_workflow_splits") and not options.get("baseline_only"):
        for row in list(runs):
            if row["role"] == "choice":
                for role in ("half1", "half2"):
                    runs.append(
                        {
                            **row,
                            "role": role,
                            "baseline": False,
                            "run": row["run"] + "_" + role,
                        }
                    )
    if sum(r["role"] in ("choice", "stress") for r in runs) > 4096:
        raise ValueError(
            "Limit workflow experiments to 4096 runs including stress tests."
        )
    for level in levels:
        if (
            level["setting"] == "minsize"
            and level["reason"] == "Minimum abundance for centroid discovery."
        ):
            if level["value"] == "4":
                level.update(
                    reason="Lower minimum used in a published 16S sediment study.",
                    source="https://pmc.ncbi.nlm.nih.gov/articles/PMC8236954/",
                )
            else:
                level["reason"] = "VSEARCH UNOISE default abundance."
        if level["source"] == VSEARCH and level["setting"] == "mapping_input":
            level["source"] = (
                "https://github.com/torognes/vsearch/wiki/Alternative-VSEARCH-pipeline"
                if level["value"] == "filtered"
                else "https://www.drive5.com/usearch/manual/cmd_otutab.html"
            )
        if (
            level["setting"] == "max_diffs"
            and level["value"] == "5"
            and level["source"] == VSEARCH
        ):
            level["source"] = (
                "https://www.drive5.com/usearch/manual/cmd_fastq_mergepairs.html"
            )
        if level["setting"] == "max_ee" and level["source"] == VSEARCH:
            level["source"] = (
                "https://pmc.ncbi.nlm.nih.gov/articles/PMC9580936/"
                if level["value"] == "1"
                else "https://doi.org/10.3390/microorganisms11051365"
            )
    return libs, runs, levels, quality


def invoke(args, cwd):
    run = subprocess.run(list(map(str, args)), cwd=cwd, capture_output=True, text=True)
    if run.returncode:
        msg = (run.stderr or run.stdout).replace(str(cwd), "<work>")
        raise ValueError(" ".join(msg.split())[-500:] or f"{args[0]} failed")


def dada(libs, config, opts, tmp, assign):
    batches = {}
    for lib in libs:
        batches.setdefault(lib["batch"], []).append(lib)
    counts, stages = {}, {}
    combine = len(batches) > 1 and config.get("chimera", "none") != "none"
    batch_config = dict(config, chimera="none") if combine else config
    outputs = []
    for i, subset in enumerate(batches.values()):
        work = tmp / str(i)
        work.mkdir()
        c, s = dada_batch(subset, batch_config, opts, work, assign)
        counts.update(c)
        stages.update(s)
        outputs.append(work / "out")
    if combine and any(counts.values()):
        code = """
        args <- commandArgs(TRUE)
        tables <- lapply(args[-(1:2)], readRDS)
        study <- do.call(dada2::mergeSequenceTables, tables)
        clean <- dada2::removeBimeraDenovo(study, method=args[1], multithread=as.integer(args[2]))
        if (!ncol(clean)) stop("No retained variants after study-wide chimera removal")
        write.table(data.frame(feature=colnames(clean), t(clean), check.names=FALSE),
                    "retained.tsv", sep="\\t", quote=FALSE, row.names=FALSE)
        """
        invoke(
            [
                "Rscript",
                "--vanilla",
                "-e",
                code,
                config["chimera"],
                opts["threads"],
                *(dest / "study_dada2_counts.rds" for dest in outputs),
            ],
            tmp,
        )
        counts = dada_counts(libs, tmp / "retained.tsv")
        for sample, row in counts.items():
            stages[sample]["retained"] = sum(row.values())
    if assign:
        for dest in outputs:
            for r in tables.rows(dest / "assignments.tsv"):
                if r["target"] in counts[r["sample"]]:
                    assign(r["sample"], int(r["fragment"]), r["target"])
    return counts, stages


def dada_counts(libs, path):
    counts = {r["Accession"]: Counter() for r in libs}
    for row in tables.rows(path):
        for sample, c in counts.items():
            n = int(row[sample])
            if n:
                c[row["feature"]] = n
    return counts


def dada_batch(libs, config, opts, tmp, assign):
    table = tmp / "input.tsv"
    tables.write_rows(
        table,
        (
            dict(
                Bioproject="study",
                RunAccession=r["Accession"],
                Fastq1=r["Fastq1"],
                Fastq2=r["Fastq2"],
                SequencingType="16S",
                Validated=1,
            )
            for r in libs
        ),
    )
    cuts = config["truncation"].split(":")
    dest = tmp / "out"
    with as_file(tools.asset("run_dada2.R")) as script:
        # The shared R entry point stays identical across PROBE and Biowzrd.
        if config.get("detect_singletons") == "on" or config.get("omega_a") == "1e-20":
            singletons = "TRUE" if config.get("detect_singletons") == "on" else "FALSE"
            omega = "1e-20" if config.get("omega_a") == "1e-20" else "1e-40"
            driver = tmp / "stress.R"
            driver.write_text(
                f"dada2::setDadaOpt(DETECT_SINGLETONS={singletons}, OMEGA_A={omega})\n"
                + script.read_text()
            )
            script = driver
        if opts.get("damage_check"):
            # The shared driver normally rejects zero-column outputs. Preserve
            # measured zero merges for the manual overlap challenge only.
            source = script.read_text(encoding="utf8")
            source = source.replace(
                "counts <- dada2::makeSequenceTable(samples)",
                "counts <- if (all(vapply(samples, nrow, integer(1)) == 0L)) "
                "matrix(0L, length(ids), 0, dimnames=list(ids, character())) "
                "else dada2::makeSequenceTable(samples)",
            )
            source = source.replace(
                'if (chimera == "none") counts',
                'if (!ncol(counts) || chimera == "none") counts',
            )
            source = source.replace("if (!ncol(clean) || !identical", "if (!identical")
            script = tmp / "damage.R"
            script.write_text(source, encoding="utf8")
        invoke(
            [
                "Rscript",
                "--vanilla",
                script.resolve(),
                "study",
                table,
                opts["threads"],
                dest,
                "-",
                "--trunc=" + cuts[0],
                "--reverse_trunc=" + (cuts[1] if len(cuts) > 1 else "0"),
                "--max_ee=" + config["max_ee"],
                "--pool=" + config["pool"],
                "--trace_reads=" + ("2" if assign else "0"),
                "--chimera=" + config["chimera"],
                "--seed=" + str(opts["seed"]),
            ],
            tmp,
        )
    counts = dada_counts(libs, dest / "counts.tsv")
    stages = {}
    for r in tables.rows(dest / "tracking.tsv"):
        stages[r["sample"]] = {
            k: int(r[k]) for k in ("filtered", "denoised", "combined", "retained")
        }
        if sum(counts[r["sample"]].values()) != int(r["retained"]):
            raise ValueError("DADA2 count and read totals disagree")
    return counts, stages


def prepare_cluster(libs, cfg, opts, tmp):
    def run(*args):
        invoke(["vsearch", *args, "--quiet", "--threads", opts["threads"]], tmp)

    queries = {}
    stages = {}
    pooled = Counter()
    for i, r in enumerate(libs):
        stages[r["Accession"]] = stage = {}
        path = r["Fastq1"]
        if r["Fastq2"]:
            merged = tmp / f"merged{i}.fq"
            run(
                "--fastq_mergepairs",
                path,
                "--reverse",
                r["Fastq2"],
                "--fastqout",
                merged,
                "--fastq_minovlen",
                cfg["min_overlap"],
                "--fastq_maxdiffs",
                cfg["max_diffs"],
                "--fastq_qmax",
                93,
            )
            path = merged
            stage["merged"] = (
                sum(1 for _ in reads.records(merged)) if merged.stat().st_size else 0
            )
        dest = tmp / f"filtered{i}.fq"
        if Path(path).stat().st_size:
            run(
                "--fastq_filter",
                path,
                "--fastq_maxee",
                cfg["max_ee"],
                "--fastq_maxns",
                0,
                "--fastq_qmax",
                93,
                "--fastqout",
                dest,
            )
        row = Counter()
        if dest.exists() and dest.stat().st_size:
            row.update(s.decode().upper() for _, s, _ in reads.records(dest))
        stage["filtered"] = sum(row.values())
        queries[r["Accession"]] = (
            dest if cfg["mapping_input"] == "filtered" else Path(path)
        )
        pooled.update(row)
    return pooled, queries, stages


def discover(pooled, workflow, cfg, opts, tmp, membership=False):
    def run(*args):
        invoke(["vsearch", *args, "--quiet", "--threads", opts["threads"]], tmp)

    seqs = sorted(pooled, key=lambda x: (-pooled[x], x))
    with (tmp / "reads.fa").open("w") as f:
        for i, s in enumerate(seqs):
            f.write(f">{i};size={pooled[s]};\n{s}\n")
    path = "reads.fa"
    if workflow == "UNOISE":
        args = [
            "--cluster_unoise",
            path,
            "--minsize",
            cfg["minsize"],
            "--unoise_alpha",
            cfg["alpha"],
        ]
    else:
        if cfg["singletons"] == "remove":
            if max(pooled.values()) < 2:
                return []
            run(
                "--sortbysize",
                path,
                "--minsize",
                2,
                "--output",
                "selected.fa",
                "--sizeout",
            )
            path = "selected.fa"
        args = ["--cluster_size", path, "--id", cfg["identity"]]
    if membership:
        args.extend(["--uc", "members.uc"])
    run(*args, "--sizein", "--sizeout", "--centroids", "centroids.fa")
    return seqs


def recruit(queries, db, seqs, cfg, opts, tmp, assign):
    def run(*args):
        invoke(["vsearch", *args, "--quiet", "--threads", opts["threads"]], tmp)

    counts = {s: Counter() for s in queries}
    # Discovery and recruitment have different denominators. Never discard a
    # query solely because it was filtered out of centroid discovery.
    query_ids = {}
    with (tmp / "queries.fa").open("w") as fasta:
        for path in queries.values():
            if path.exists() and path.stat().st_size:
                for _, seq, _ in reads.records(path):
                    seq = seq.upper()
                    if seq not in query_ids:
                        query_ids[seq] = len(query_ids)
                        fasta.write(f">{query_ids[seq]}\n{seq.decode()}\n")
    exhaustive = cfg["assignment_search"] == "best"
    run(
        "--usearch_global",
        "queries.fa",
        "--db",
        db,
        "--id",
        cfg.get("identity", cfg.get("assignment_identity")),
        "--maxaccepts",
        0 if exhaustive else 1,
        "--maxrejects",
        0 if exhaustive else 32,
        "--maxhits",
        1,
        "--strand",
        "plus",
        "--uc",
        "map.uc",
    )
    mapping = {}
    with (tmp / "map.uc").open() as f:
        for line in f:
            fields = line.split("\t")
            if fields[0] == "H":
                mapping[int(fields[8])] = seqs[int(fields[9].split(";")[0])]
    for sample, path in queries.items():
        if not path.exists() or not path.stat().st_size:
            continue
        for label, seq, _ in reads.records(path):
            target = mapping.get(query_ids[seq.upper()])
            if target:
                counts[sample][target] += 1
                if assign:
                    assign(sample, int(label), target)
    return counts


def cluster(libs, workflow, cfg, opts, tmp, assign):
    def run(*args):
        invoke(["vsearch", *args, "--quiet", "--threads", opts["threads"]], tmp)

    pooled, queries, stages = prepare_cluster(libs, cfg, opts, tmp)
    counts = {s: Counter() for s in queries}
    if not pooled:
        return counts, stages
    seqs = discover(pooled, workflow, cfg, opts, tmp)
    if not seqs:
        return counts, stages
    db = "centroids.fa"
    if not (tmp / db).stat().st_size:
        return counts, stages
    if cfg["chimera"] != "none":
        run("--" + cfg["chimera"], db, "--nonchimeras", "clean.fa")
        db = "clean.fa"
    if not (tmp / db).stat().st_size:
        return counts, stages
    return recruit(queries, db, seqs, cfg, opts, tmp, assign), stages


def prepared(libs, inventory, opts, tmp):
    """Use the same fragment positions and complementary halves for every method."""
    from contextlib import ExitStack

    import numpy as np

    sources = {"choice": []}
    if not opts.get("no_workflow_splits"):
        sources.update(half1=[], half2=[])
    for i, (lib, meta) in enumerate(zip(libs, inventory)):
        n = meta["available"]
        if len(sources) > 1 and n < 2:
            raise ValueError("Split controls need at least two fragments per sample")
        rng = np.random.default_rng([opts["seed"], i])
        mask = np.arange(n) < n // 2
        rng.shuffle(mask)
        with ExitStack() as stack:
            files = {}
            for role in sources:
                entry = dict(Accession=lib["Accession"], Fastq2="", batch=lib["batch"])
                files[role] = []
                for side in range(2 if lib["Fastq2"] else 1):
                    path = tmp / f"{i}-{role}-{side}.fq"
                    entry["Fastq" + str(side + 1)] = str(path)
                    files[role].append(stack.enter_context(path.open("wb")))
                sources[role].append(entry)
            for j, pair in enumerate(
                reads.paired_records(lib["Fastq1"], lib["Fastq2"] or None)
            ):
                for side, (_, seq, q) in enumerate(pair):
                    record = b"@%d\n%s\n+\n%s\n" % (j, seq, q)
                    files["choice"][side].write(record)
                    if len(sources) > 1:
                        files["half1" if mask[j] else "half2"][side].write(record)
    return sources


def execute(libs, design, opts, inventory, traces):
    with TemporaryDirectory() as tmp:
        sources = prepared(libs, inventory, opts, Path(tmp))
        return run_grid(sources, design, opts, inventory, traces)


def run_grid(sources, design, opts, inventory, traces):
    matrices, tracking, mappings, errors = {}, [], {}, {}
    sizes = {r["sample"]: r["available"] for r in inventory}
    for row in progress(design):
        run, w = row["run"], row["workflow"]
        role = row["role"]
        libs = sources.get(role, sources["choice"])
        totals = {
            s: (n // 2 if role == "half1" else n - n // 2 if role == "half2" else n)
            for s, n in sizes.items()
        }
        if role == "choice" and w not in ("Deblur", "mothur"):
            from array import array

            labels = {"Lost": 0}
            indexes = {s: array("I", [0]) * n for s, n in sizes.items()}

            def assign(sample, j, seq):
                if j < 0 or j >= sizes[sample] or indexes[sample][j]:
                    raise ValueError("Invalid or duplicate fragment")
                indexes[sample][j] = labels.setdefault(seq, len(labels))
        else:
            assign = None
        cfg = {k: v[1] for k, v in json.loads(row["configuration"]).items()}
        try:
            with TemporaryDirectory() as folder:
                tmp = Path(folder)
                from . import extra_workflows

                if w == "DADA2":
                    counts, stages = dada(libs, cfg, opts, tmp, assign)
                elif w == "Swarm":
                    counts, stages = extra_workflows.swarm(libs, cfg, opts, tmp, assign)
                elif w == "Deblur":
                    counts, stages = extra_workflows.deblur(libs, cfg, opts, tmp)
                elif w == "mothur":
                    counts, stages = extra_workflows.mothur(
                        libs, cfg, opts, tmp, opts["study_folder"]
                    )
                else:
                    counts, stages = cluster(libs, w, cfg, opts, tmp, assign)
        except (ValueError, subprocess.SubprocessError) as exc:
            errors[run] = str(exc)
            continue
        if assign:
            names = list(labels)
            for s, c in counts.items():
                if Counter(names[j] for j in indexes[s] if j) != c:
                    raise ValueError("Fragment assignments disagree with native counts")
            traces[run] = (names, indexes)
        for s, c in counts.items():
            n = sum(c.values())
            if n > totals[s]:
                raise ValueError("Read count exceeds input")
            before = totals[s]
            if w != "DADA2":
                stages[s]["assigned"] = n
            for step, after in stages[s].items():
                if step == "assigned" and cfg.get("mapping_input") in ("merged", "raw"):
                    before = stages[s].get("merged", totals[s])
                if after > before:
                    raise ValueError("Read accounting increased during " + step)
                tracking.append(
                    dict(
                        run=run,
                        sample=s,
                        step=step,
                        input_stage=cfg["mapping_input"]
                        if step == "assigned" and "mapping_input" in cfg
                        else "previous",
                        reads_in=before,
                        reads_out=after,
                        lost=before - after,
                        loss_pct=100 * (before - after) / before if before else "",
                    )
                )
                before = after
            for f in c:
                mappings[run, f] = f
            c["Lost"] = totals[s] - n
        matrices[run] = {"final": counts}
    return matrices, tracking, mappings, errors


def genus_tables(folder, native, opts, verified_genus=None):
    """Map native variants before projection, using one reference for every workflow."""
    reference = next(
        (folder / n for n in ("genus.fa.gz", "genus.fa") if (folder / n).is_file()),
        None,
    )
    manual = folder / "genus.tsv"
    if not reference and not manual.is_file():
        return None
    if (
        sum((folder / n).is_file() for n in ("genus.fa.gz", "genus.fa", "genus.tsv"))
        != 1
    ):
        raise ValueError("Supply just one genus.tsv or DADA2 genus training FASTA.")
    from . import spread

    # DADA2 can break taxonomic ties randomly even after set.seed().
    if verified_genus is not None:
        manual = verified_genus
    if manual.is_file():
        taxonomy = {}
        for r in tables.rows(manual, ["feature", "genus"]):
            if (
                r["feature"] in taxonomy
                or not r["feature"].strip()
                or r["genus"] == "Lost"
            ):
                raise ValueError(
                    "Use unique native identifiers and valid genera in genus.tsv"
                )
            taxonomy[r["feature"]] = r["genus"].strip() or "Unassigned"
    else:
        seqs = sorted(
            {
                r["feature"]
                for r in tables.rows(native)
                if r["feature"] not in spread.RESERVED
            }
        )
        if any(set(s.upper()) - set("ACGTN") for s in seqs):
            raise ValueError(
                "Training FASTA requires native DNA sequences. Supply genus.tsv for other identifiers."
            )
        with TemporaryDirectory() as td:
            tmp = Path(td)
            (tmp / "seq").write_text("\n".join(seqs) + "\n")
            code = """args <- commandArgs(TRUE)
set.seed(as.integer(args[2]))
x <- readLines("seq")
a <- dada2::assignTaxonomy(x, args[1], minBoot=50, multithread=1)
stopifnot("Genus" %in% colnames(a), identical(rownames(a), x))
writeLines(ifelse(is.na(a[,"Genus"]), "Unassigned", a[,"Genus"]), "result")"""
            invoke(["Rscript", "--vanilla", "-e", code, reference, opts["seed"]], tmp)
            taxonomy = dict(
                zip(seqs, (tmp / "result").read_text().splitlines(), strict=True)
            )
    matrices = {}
    for r in tables.rows(native):
        if r.get("stage", "final") != "final":
            continue
        c = matrices.setdefault(r["run"], {"final": {}})["final"].setdefault(
            r["sample"], Counter()
        )
        f = r["feature"]
        key = f if f in spread.RESERVED else taxonomy.setdefault(f, "Unassigned")
        c[key] += float(r["count"])
    return matrices, taxonomy


def genus_comparison(
    folder, root, opts, design, blocks, sections, traces, errors, verified_genus=None
):
    from . import sensitivity, stability

    native = root / "native_counts.tsv"
    result = (
        genus_tables(folder, native, opts, verified_genus) if native.exists() else None
    )
    if result is None:
        return {}, []
    matrices, taxonomy = result
    for run, reason in errors.items():
        if reason:
            matrices.pop(run, None)
    if matrices:
        tables.write_rows(root / "genus_counts.tsv", sensitivity.long_rows(matrices))
    status, samples, _ = sensitivity.output_rows(design, matrices, errors, {})
    inputs = dict(run_status=status, sample_metrics=samples, design=design)
    if opts["case"]:
        inputs.update(
            stability.compare(
                folder,
                design,
                matrices,
                blocks,
                opts["case"],
                opts["control"],
                opts["seed"],
                opts["da_draws"],
                opts["gamma"],
                include_halves=True,
            )
        )
    mapped = {
        i: ([taxonomy.get(f, "Unassigned") if f != "Lost" else f for f in labels], a)
        for i, (labels, a) in traces.items()
    }
    from . import study

    result, warnings = compare(
        folder, design, matrices, blocks, opts, inputs, set(), mapped
    )
    result["example_abundance"] = []
    result["taxon_sources"] = list(
        study.sources(
            design, status, matrices, blocks, set(), result["example_abundance"]
        )
    )
    for k in ("pipeline_effects", "conclusions", "conclusion_runs"):
        if k in inputs:
            result[k] = inputs[k]
    for table in result.values():
        for r in table:
            r["dataset"] += " · genus"
    for row in result.get("matching_audit", []):
        row["level"] = "genus"
    result["genus_map"] = [
        dict(feature=f, genus=g) for f, g in sorted(taxonomy.items())
    ]
    result["genus_status"] = status
    result["genus_coverage"] = samples
    return result, ["Genus comparison · " + w for w in warnings]


def partition(gram, groups, configs):
    """Equal workflow weights, then equal weights over each surviving grid."""
    import numpy as np

    from . import spread

    n = len(gram)
    centers = []
    within = []
    for w, idx in groups.items():
        p = np.zeros(n)
        p[idx] = 1 / len(idx)
        centers.append(p)
        amount = float(gram.diagonal()[idx].mean() - p @ gram @ p)
        if np.all(gram[idx] == gram[idx[0]]):
            amount = 0.0
        within.append((w, max(0.0, amount)))
    z = np.array(centers)
    z -= z.mean(axis=0)
    between = max(0.0, float(((z @ gram) * z).sum() / len(z)))
    total = between + sum(x for _, x in within) / len(groups)

    def row(workflow, source, value, denom):
        return dict(
            workflow=workflow,
            source=source,
            variance=value,
            total=denom,
            share_pct=100 * value / denom if denom else "",
        )

    yield row("All", "Between workflows", between, total)
    yield row("All", "Within workflows", total - between, total)
    for (w, amount), p in zip(within, centers):
        idx = groups[w]
        grid = [configs[i] for i in idx]
        if math.prod(len({c[k] for c in grid}) for k in grid[0]) != len(grid):
            # Missing cells correlate setting contrasts. Reuse the joint split
            # without attributing shared variation twice or imputing failures.
            basis = spread.joint_basis(grid)
            if basis is None:
                yield row(w, "Unresolved", amount, amount)
                continue
            energy = spread.joint_energy(gram[np.ix_(idx, idx)], basis)
            effects = Counter()
            for (setting, _), value in zip(basis[2][:-1], energy[:-1]):
                effects[setting] += float(value)
            for setting, value in effects.items():
                yield row(w, setting, value, amount)
            yield row(w, "Residual", max(0.0, amount - sum(effects.values())), amount)
            continue
        assigned = 0.0
        for setting in configs[idx[0]]:
            levels = {configs[i][setting] for i in idx}
            if len(levels) < 2:
                continue
            value = 0.0
            for level in sorted(levels):
                selected = [i for i in idx if configs[i][setting] == level]
                q = -p.copy()
                q[selected] += 1 / len(selected)
                value += float(q @ gram @ q) / len(levels)
            if value > amount - assigned + 1e-9 * max(1.0, abs(gram).max()):
                raise ValueError(
                    "Setting variance exceeded the workflow total. Check grid balance."
                )
            value = min(max(0.0, value), max(0.0, amount - assigned))
            assigned += value
            yield row(w, setting, value, amount)
        yield row(w, "Interactions", max(0.0, amount - assigned), amount)


def matched_changes(d, ids, configs, groups, full, names, weights, traces, out):
    """Attribute changes only to pairs that differ at a single workflow setting."""
    from collections import defaultdict

    from . import joint

    sizes = defaultdict(Counter)
    pairs = defaultdict(list)
    for w, idx in groups.items():
        for k, x, y in joint.contrasts([configs[i] for i in idx]):
            i, j = idx[x], idx[y]
            pairs[w, k].append((i, j))
            for s, weight in zip(names, weights):
                a, b = full[i][s], full[j][s]
                na, nb = sum(a.values()), sum(b.values())
                features = a.keys() | b.keys()
                values = sizes[w, k]
                values["counts"] += weight * sum(
                    abs(a.get(f, 0) - b.get(f, 0)) for f in features
                )
                values["depth"] += weight * abs(na - nb)
                values["richness"] += weight * abs(len(a) - len(b))
                values["zeros"] = values["richness"]
                values["detection"] += weight * len(a.keys() ^ b.keys())
                values["composition"] += (
                    50
                    * weight
                    * sum(abs(a.get(f, 0) / na - b.get(f, 0) / nb) for f in features)
                )
                for u, v, old, new in ((i, j, a, b), (j, i, b, a)):
                    missing = {f: n for f, n in old.items() if f not in new}
                    if not missing:
                        continue
                    paths = joint.trace_zero(traces, ids[u], ids[v], s, missing, k)
                    for f, routes in paths.items():
                        for (fate, target), n in routes.items():
                            out["read_fates"].append(
                                dict(
                                    dataset=d,
                                    step=w + " · " + k,
                                    option_a=ids[u],
                                    option_b=ids[v],
                                    sample=s,
                                    feature=f,
                                    fate=fate,
                                    destination=target,
                                    reads=n,
                                )
                            )
    return pairs, sizes


def summarize_grid(
    d, metric, gram, configs, groups, out, pairs, sizes, noise=None, unsupported=()
):
    rows = list(partition(gram, groups, configs))
    ref = (
        {}
        if noise is None
        else {
            (r["workflow"], r["source"]): r["variance"]
            for r in partition(noise, groups, configs)
            if r["workflow"] not in unsupported
        }
    )
    for r in rows:
        key = r["workflow"], r["source"]
        r["matched_pairs"] = len(pairs.get(key, []))
        r["mean_change"] = (
            sizes[key][metric] / len(pairs[key])
            if key in pairs and metric in sizes[key]
            else ""
        )
        r["split_variance"] = ref.get(key, "")
        r["noise_pct_of_total"] = (
            100 * ref[key] / r["total"] if key in ref and r["total"] else ""
        )
        out["workflow_shares"].append(dict(dataset=d, outcome=metric, **r))

    def leader(data, w):
        ranks = [
            r
            for r in data
            if r["workflow"] == w
            and r["source"] not in {"Interactions", "Residual", "Unresolved"}
            and r["variance"] > 0
        ]
        return max(ranks, key=lambda r: r["variance"])["source"] if ranks else ""

    for w, idx in groups.items():
        top = leader(rows, w)
        for k in configs[idx[0]]:
            levels = sorted({configs[i][k] for i in idx})
            if len(levels) < 2:
                continue
            for level in levels:
                subset = {**groups, w: [i for i in idx if configs[i][k] != level]}
                trial = list(partition(gram, subset, configs))
                after = leader(trial, w)
                out["workflow_omissions"].append(
                    dict(
                        dataset=d,
                        outcome=metric,
                        workflow=w,
                        setting=k,
                        omitted=joint_label(level),
                        original_leader=top,
                        new_leader=after,
                        changed=after != top,
                        leader_fixed=k == top and len(levels) == 2,
                        between_pct=trial[0]["share_pct"],
                        remaining_shares=json.dumps(
                            {
                                r["source"]: r["share_pct"]
                                for r in trial
                                if r["workflow"] == w
                            },
                            sort_keys=True,
                        ),
                    )
                )


def is_deblur(row):
    import re

    return bool(re.search(r"\bdeblur\b", row["workflow"].replace("_", " "), re.I))


def joint_label(level):
    return " · ".join(level)


def compare(folder, design, matrices, blocks, opts, sections, depth_only, traces=None):
    from collections import defaultdict

    import numpy as np

    from . import joint, spread

    parsed = joint.normalize(design, folder)
    # Only eligible primary runs receive group-zero flags. Keep one export schema.
    for result in sections.get("pipeline_effects", []):
        result["zero_group"] = ""
    out = defaultdict(list)
    warnings = []
    statuses = {r["run"]: r["status"] for r in sections["run_status"]}
    labels = {}
    if (folder / "groups.tsv").is_file():
        for r in tables.rows(folder / "groups.tsv", ["dataset", "sample", "group"]):
            labels[r["dataset"], r["sample"]] = r["group"]
    for d in sorted({r["dataset"] for r in design}):
        rows = [r for r in design if r["dataset"] == d and r["role"] == "choice"]
        validation = [r for r in design if r["dataset"] == d and is_deblur(r)]
        if validation:
            warnings.append(
                f"{d} · Deblur is for validation only. Its counts stay in the export and are excluded from all main comparisons."
            )
        if not rows:
            if validation:
                continue
            raise ValueError("Each dataset needs primary workflows")
        early = [
            r["sample"] for r in sections.get("sampling", []) if r.get("early_decline")
        ]
        if any(r.get("check_binning") for r in sections.get("sampling", [])):
            warnings.append(
                f"{d} · Five or fewer observed quality scores in a mate. Check encoding, binning and the DADA2 error model before interpretation."
            )
        if early:
            warnings.append(
                f"{d} · Quality declines at least 20 bases earlier than typical in: {', '.join(early)}. Review quality_bins.tsv."
            )
        if len(rows) > 4096:
            raise ValueError("Use at most 4096 main configurations per study.")
        ids = [r["run"] for r in rows]
        configs = [parsed[i] for i in ids]
        groups = defaultdict(list)
        for i, r in enumerate(rows):
            w = r["workflow"]
            if not w.strip() or w == "All":
                raise ValueError("Give each workflow a distinct name other than All")
            groups[w].append(i)
            for k, (method, setting) in configs[i].items():
                out["pipeline_options"].append(
                    dict(dataset=d, run=ids[i], step=k, method=method, setting=setting)
                )
        for w, idx in groups.items():
            size = math.prod(len({configs[i][k] for i in idx}) for k in configs[idx[0]])
            if size != len(idx):
                raise ValueError(
                    f"{w} needs the complete main grid. Include failed runs and mark unusual alternatives as stress."
                )
            out["workflow_status"].append(
                dict(
                    dataset=d,
                    workflow=w,
                    planned=len(idx),
                    finished=sum(statuses[ids[i]] == "finished" for i in idx),
                    failed=sum(statuses[ids[i]] == "failed" for i in idx),
                    empty=sum(statuses[ids[i]] == "empty" for i in idx),
                )
            )
        keep = [i for i, run in enumerate(ids) if statuses[run] == "finished"]
        if len(keep) != len(ids):
            warnings.append(
                f"{d} · {len(rows) - len(keep)} failed or empty main runs excluded. "
                f"Shares describe the {len(keep)} surviving configurations only. "
                "Failures may bias comparisons. See run_status.tsv."
            )
            if not keep:
                continue
            ids = [ids[i] for i in keep]
            configs = [configs[i] for i in keep]
            groups = defaultdict(list)
            for j, i in enumerate(keep):
                groups[rows[i]["workflow"]].append(j)
        full = [
            {
                s: {f: v for f, v in c.items() if v and f not in spread.RESERVED}
                for s, c in matrices[i]["final"].items()
            }
            for i in ids
        ]
        names = sorted(full[0])
        if any(sorted(r) != names for r in full):
            raise ValueError("Workflow samples must match")
        features = sorted({f for x in full for c in x.values() for f in c})
        out["grid"].append(
            dict(
                dataset=d,
                features=len(features),
                pipelines=len(ids),
                samples=len(names),
            )
        )
        if d not in depth_only:
            joint.profiles(d, ids, full, features, labels, sections, out, opts["case"])
        units = [blocks.get((d, s), s) for s in names]
        sizes = Counter(units)
        distances = Counter()
        for s, u in [] if d in depth_only else zip(names, units):
            samples = [x[s] for x in full]
            universe = sorted({f for x in samples for f in x})
            a = joint.vectors(samples, universe, "counts")
            rel = a / a.sum(axis=1, keepdims=True)
            means = {
                w: (a[idx].mean(axis=0), rel[idx].mean(axis=0))
                for w, idx in groups.items()
            }
            weight = 1 / len(sizes) / sizes[u]
            for left, right in combinations(groups, 2):
                for j in (0, 1):
                    distances[left, right, j] += (
                        float(np.abs(means[left][j] - means[right][j]).sum()) * weight
                    )
        for left, right in combinations([] if d in depth_only else groups, 2):
            out["workflow_distances"].append(
                dict(
                    dataset=d,
                    workflow_a=left,
                    workflow_b=right,
                    mean_absolute_count_sum=distances[left, right, 0],
                    composition_moved_pct=50 * distances[left, right, 1],
                )
            )

        weights = [1 / len(sizes) / sizes[u] for u in units]
        pairs, magnitudes = (
            ({}, {})
            if d in depth_only
            else matched_changes(
                d, ids, configs, groups, full, names, weights, traces or {}, out
            )
        )
        linked = {
            (r["workflow"], tuple(parsed[r["run"]].items()), r["role"]): r["run"]
            for r in design
            if r["dataset"] == d
        }
        by_id = {r["run"]: r for r in rows}
        halves_ids = [
            [
                linked.get((by_id[i]["workflow"], tuple(parsed[i].items()), role))
                for i in ids
            ]
            for role in ("half1", "half2")
        ]
        unsupported = {
            w
            for w, idx in groups.items()
            if any(
                statuses.get(h[i]) != "finished"
                or sorted(matrices[h[i]]["final"]) != names
                for h in halves_ids
                for i in idx
            )
        }
        if unsupported and not opts.get("no_workflow_splits"):
            warnings.append(
                f"{d} · Split controls missing, failed or empty for {', '.join(sorted(unsupported))}. Overall noise unavailable."
            )
            unsupported.add("All")
        controls = []
        if set(groups) - unsupported:
            for half in halves_ids:
                # Equal placeholders preserve array coordinates only. Never report their reference.
                controls.append(
                    [
                        full[i]
                        if by_id[ids[i]]["workflow"] in unsupported
                        else {
                            s: {
                                f: v
                                for f, v in x.items()
                                if f not in spread.RESERVED and v
                            }
                            for s, x in matrices[r]["final"].items()
                        }
                        for i, r in enumerate(half)
                    ]
                )
        from . import diagnostics, effects

        out["sample_depth"].extend(
            diagnostics.sample_depth(d, s, full, groups) for s in names
        )
        if d not in depth_only:
            out["effect_points"].extend(
                effects.points(
                    d,
                    names,
                    groups,
                    full,
                    units,
                    labels,
                    pairs,
                    controls,
                    unsupported,
                    bool(blocks),
                )
            )
            sequences = {
                r["feature"]: r["sequence"]
                for r in sections.get("shared_regions", [])
                if r["dataset"] == d
            }
            diagnostics.matching(d, ids, full, out, sequences)
            warnings.extend(
                diagnostics.cells(
                    d, ids, groups, configs, full, names, controls, unsupported, out
                )
            )
            if opts["case"]:
                diagnostics.findings(d, ids, sections, out)
        for metric in (
            ("depth",)
            if d in depth_only
            else ("counts", "composition", "depth", "richness", "zeros", "detection")
        ):
            gram = np.zeros((len(ids), len(ids)))
            noise = np.zeros_like(gram) if controls else None
            for s, u in zip(names, units):
                samples = [x[s] for x in full]
                universe = (
                    features
                    if metric == "zeros"
                    else sorted({f for x in samples for f in x})
                )
                halves = [[v[s] for v in x] for x in controls]
                if halves and metric not in ("depth", "richness", "zeros"):
                    universe = sorted(
                        set(universe) | {f for x in halves for y in x for f in y}
                    )
                g, reference = joint.sample_grams(samples, universe, halves, metric)
                if reference is not None:
                    noise += reference / (len(sizes) * sizes[u])
                gram += g / (len(sizes) * sizes[u])
            summarize_grid(
                d,
                metric,
                gram,
                configs,
                groups,
                out,
                pairs,
                magnitudes,
                noise,
                unsupported,
            )
        if opts["case"]:
            panel = [r for r in out["taxon_profiles"] if r["dataset"] == d]
            sig = sorted({r["feature"] for r in panel if r["state"] == "significant"})
            if not sig:
                warnings.append(
                    f"{d} · No significant feature for the findings split. Check ALDEx3 coverage."
                )
                continue
            selected = set(sig)
            states = {
                (r["run"], r["feature"]): r["state"]
                for r in panel
                if r["feature"] in selected
            }
            if "test unavailable" in states.values():
                warnings.append(
                    f"{d} · Missing tests on the significant panel. Findings split withheld."
                )
                continue
            z = np.array([[states[i, f] for f in sig] for i in ids])
            x = np.concatenate(
                [z == k for k in ("significant", "not significant", "not detected")],
                axis=1,
            ).astype(float)
            x -= x[0].copy()
            for key, matches in pairs.items():
                magnitudes[key]["findings"] = sum(
                    int((z[i] != z[j]).sum()) for i, j in matches
                )
            missing = set(unsupported)
            q = {
                (r["run"], r["feature"]): r["p_adj_bh"]
                for r in sections["pipeline_effects"]
                if r["dataset"] == d
            }
            controls_encoded = []
            for half in halves_ids:
                encoded = np.zeros((len(ids), len(sig), 3))
                for i, run in enumerate(half):
                    workflow = by_id[ids[i]]["workflow"]
                    if workflow in missing:
                        continue
                    present = {
                        f
                        for c in matrices[run]["final"].values()
                        for f, n in c.items()
                        if n
                    }
                    for j, f in enumerate(sig):
                        if f in present and q.get((run, f), "") == "":
                            missing.update((workflow, "All"))
                            break
                        state = 0 if f not in present else 1 + int(q[run, f] < 0.05)
                        encoded[i, j, state] = 1
                controls_encoded.append(encoded.reshape(len(ids), -1))
            delta = (controls_encoded[0] - controls_encoded[1]) / 2
            summarize_grid(
                d,
                "findings",
                (x @ x.T) / 2,
                configs,
                groups,
                out,
                pairs,
                magnitudes,
                delta @ delta.T,
                missing,
            )
    return dict(out), warnings
