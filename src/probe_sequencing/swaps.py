"""Diagnostic paths between verified native workflow baselines."""

import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from . import extra_workflows as extra
from . import (
    pipelines,
    preparation,
    reads,
    reports,
    resolution,
    sensitivity,
    tables,
    tools,
)
from . import workflows as wf

STEPS = dict(
    A="Read preparation", B="Denoising or clustering", C="Chimera removal", D="Counting"
)
ORDERS = ("ABCD", "DCBA")
PAIRS = (("DADA2", "UNOISE"), ("DADA2", "OTU"), ("DADA2", "Swarm"), ("UNOISE", "OTU"))
DIAGNOSTIC = "used only to find the cause"


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


class Cache:
    def __init__(self, root, context):
        self.root = root.resolve()
        self.root.mkdir(parents=True, exist_ok=True)
        self.context = digest(context)
        self.seen = {}
        self.built = 0

    def block(self, stage, parents, settings, build):
        spec = dict(
            stage=stage,
            context=self.context,
            inputs=[p.name for p in parents],
            settings=settings,
        )
        key = stage + "-" + digest(spec)
        if key in self.seen:
            return self.seen[key]
        path = self.root / key
        if path.exists():
            manifest = json.loads((path / "block.json").read_text())
            actual = pipelines.inventory({"data": path / "data"})
            if manifest != dict(spec, files=actual):
                raise ValueError(f"Cache verification failed for {key}")
        else:
            print(f"Building {stage} {settings}", file=sys.stderr, flush=True)
            with TemporaryDirectory(dir=self.root) as name:
                temp = Path(name)
                data = temp / "data"
                data.mkdir()
                build(data)
                spec["files"] = pipelines.inventory({"data": data})
                (temp / "block.json").write_text(json.dumps(spec, indent=2))
                temp.rename(path)
            self.built += 1
        self.seen[key] = path
        return path


def save_counts(folder, counts):
    (folder / "counts.json").write_text(json.dumps(counts))


def load_counts(folder):
    return {
        s: Counter(c)
        for s, c in json.loads((folder / "counts.json").read_text()).items()
    }


def batches(libs):
    groups = defaultdict(list)
    for lib in libs:
        groups[lib["batch"]].append(lib)
    return groups.values()


def prepare_native(folder, libs, cfg, opts):
    # The normal paired driver produces both filtered mates and pre-chimera counts in one pass.
    counts, _ = wf.dada(libs, dict(cfg, chimera="none"), opts, folder, None)
    save_counts(folder, counts)


def prepare_reads(folder, libs, mode, cfg, opts):
    if mode == "vsearch":
        wf.prepare_cluster(libs, dict(cfg, mapping_input="merged"), opts, folder)
        return
    bridge = (
        ["--fastq_minovlen", 10, "--fastq_maxdiffs", 10, "--fastq_qmax", 93]
        if mode == "DADA2"
        else []
    )
    for i, lib in enumerate(libs):
        if lib["Fastq2"]:
            wf.invoke(
                [
                    "vsearch",
                    "--fastq_mergepairs",
                    lib["Fastq1"],
                    "--reverse",
                    lib["Fastq2"],
                    "--fastqout",
                    folder / f"merged{i}.fq",
                    *bridge,
                    "--threads",
                    opts["threads"],
                ],
                folder,
            )


def unambiguous(paths, folder):
    result = {}
    for i, (sample, path) in enumerate(paths.items()):
        result[sample] = folder / f"clean{i}.fq"
        with result[sample].open("wb") as out:
            for label, seq, q in records(path):
                if not set(seq.upper()) - set(b"ACGT"):
                    out.write(b"@%s\n%s\n+\n%s\n" % (label, seq, q))
        if not result[sample].stat().st_size:
            raise ValueError(f"No unambiguous reads for {sample}")
    return result


def infer_single(folder, libs, paths, cfg, opts, swarm=False):
    if swarm:
        # Match Swarm's A/C/G/T check before handing merged reads to DADA2.
        paths = unambiguous(paths, folder)
    code = """
    a <- commandArgs(TRUE)
    set.seed(as.integer(a[1]))
    x <- read.delim("input.tsv", colClasses="character", quote="", comment.char="")
    threads <- as.integer(a[2])
    pool <- switch(a[3], independent=FALSE, pooled=TRUE, pseudo="pseudo")
    err <- dada2::learnErrors(x$path, nbases=1e8, randomize=TRUE, multithread=threads)
    derep <- setNames(lapply(x$path, dada2::derepFastq), x$sample)
    fit <- dada2::dada(derep,err=err,pool=pool,multithread=threads)
    if (inherits(fit,"dada")) fit <- setNames(list(fit), x$sample)
    counts <- dada2::makeSequenceTable(fit)
    write.table(data.frame(feature=colnames(counts),t(counts),check.names=FALSE),
                "table.tsv",sep="\\t",quote=FALSE,row.names=FALSE)
    """
    counts = {}
    for i, group in enumerate(batches(libs)):
        work = folder / str(i)
        work.mkdir()
        tables.write_rows(
            work / "input.tsv",
            (dict(sample=r["Accession"], path=paths[r["Accession"]]) for r in group),
        )
        wf.invoke(
            [
                "Rscript",
                "--vanilla",
                "-e",
                code,
                opts["seed"],
                opts["threads"],
                cfg["pool"],
            ],
            work,
        )
        counts.update(wf.dada_counts(group, work / "table.tsv"))
    save_counts(folder, counts)


def records(path):
    if path.exists() and path.stat().st_size:
        yield from reads.records(path)


def discover(folder, paths, method, cfg, opts):
    per_sample, pooled, quality = {}, Counter(), {}
    for sample, path in paths.items():
        row = per_sample[sample] = Counter()
        for _, seq, q in records(path):
            key = seq.decode().upper()
            if set(key) - set("ACGT"):
                continue
            row[key] += 1
            if method == "Swarm":
                error = math.fsum(extra.ERROR_PROB[x] for x in q) / len(q)
                quality[key] = min(quality.get(key, 1), error)
        pooled.update(row)
    if not pooled:
        raise ValueError(f"No sequences for {method}")
    mapping = {}
    if method == "Swarm":
        seqs = extra.swarm_seeds(pooled, cfg, opts, folder)
        (folder / "seeds.fa").rename(folder / "centroids.fa")
        for line in (folder / "clusters").read_text().splitlines():
            members = [seqs[int(x.split(";")[0])] for x in line.split()]
            mapping.update(dict.fromkeys(members, members[0]))
        (folder / "quality.json").write_text(
            json.dumps({seq: quality[seq] for seq in set(mapping.values())})
        )
    else:
        seqs = wf.discover(pooled, method, cfg, opts, folder, membership=True)
        if not seqs:
            raise ValueError(f"No centroids for {method}")
        with (folder / "members.uc").open() as stream:
            for line in stream:
                fields = line.rstrip().split("\t")
                if fields[0] in ("S", "H"):
                    src = seqs[int(fields[8].split(";")[0])]
                    mapping[src] = (
                        src if fields[0] == "S" else seqs[int(fields[9].split(";")[0])]
                    )
    counts = {}
    for sample, row in per_sample.items():
        target = counts[sample] = Counter()
        for seq, n in row.items():
            if seq in mapping:
                target[mapping[seq]] += n
    save_counts(folder, counts)


def chimera(folder, source, method, opts):
    counts = load_counts(source)
    totals = Counter()
    for row in counts.values():
        totals.update(row)
    if not totals:
        raise ValueError("No sequences before chimera removal")
    seqs = sorted(totals, key=lambda s: (-totals[s], s))
    if method in ("consensus", "pooled", "per-sample"):
        tables.write_rows(
            folder / "input.tsv",
            (
                dict(
                    feature=f, **{f"s{i}": c[f] for i, c in enumerate(counts.values())}
                )
                for f in seqs
            ),
        )
        code = """
        a <- commandArgs(TRUE)
        x <- t(as.matrix(read.delim("input.tsv",row.names=1)))
        params <- list(x, method=a[1], multithread=as.integer(a[2]))
        if (a[3] != "default") params$minFoldParentOverAbundance <- as.numeric(a[3])
        clean <- do.call(dada2::removeBimeraDenovo, params)
        write.table(t(clean),"output.tsv",col.names=FALSE,quote=FALSE,sep="\\t")
        """
        wf.invoke(
            [
                "Rscript",
                "--vanilla",
                "-e",
                code,
                method,
                opts["threads"],
                opts.get("min_fold", "default"),
            ],
            folder,
        )
        clean = {s: Counter() for s in counts}
        for line in (folder / "output.tsv").read_text().splitlines():
            seq, *vals = line.split("\t")
            for row, v in zip(clean.values(), vals):
                if int(v):
                    row[seq] = int(v)
        save_counts(folder, clean)
        return
    db = source / "centroids.fa"
    if not db.exists():
        db = folder / "raw.fa"
        db.write_text(
            "".join(f">{i};size={totals[f]};\n{f}\n" for i, f in enumerate(seqs))
        )
    if method == "none":
        retained = extra.fasta(db)
    elif method in ("uchime_denovo", "uchime3_denovo"):
        wf.invoke(
            [
                "vsearch",
                "--" + method,
                db,
                "--nonchimeras",
                "clean.fa",
                "--threads",
                opts["threads"],
            ],
            folder,
        )
        retained = extra.fasta(folder / "clean.fa")
    else:
        raise ValueError(f"Unknown chimera option {method}")
    keep = set(retained.values())
    save_counts(
        folder,
        {s: {f: n for f, n in row.items() if f in keep} for s, row in counts.items()},
    )
    (folder / "order.json").write_text(json.dumps(list(retained.values())))


def count(folder, source, seeds, paths, settings, opts):
    counts = load_counts(source)
    if settings["method"] == "map":
        seqs = (
            json.loads((source / "order.json").read_text())
            if (source / "order.json").exists()
            else sorted(set().union(*counts.values()))
        )
        if not seqs:
            raise ValueError("No sequences for recruitment")
        (folder / "db.fa").write_text(
            "".join(f">{i}\n{f}\n" for i, f in enumerate(seqs))
        )
        counts = wf.recruit(paths, "db.fa", seqs, settings, opts, folder, None)
    elif settings["method"] == "Swarm":
        quality = json.loads((seeds / "quality.json").read_text())
        total, spread = Counter(), Counter()
        for row in counts.values():
            total.update(row)
            spread.update(row.keys())
        counts = {
            s: {
                f: n
                for f, n in row.items()
                if quality[f] <= 0.0002 and (total[f] >= 3 or spread[f] >= 2)
            }
            for s, row in counts.items()
        }
    save_counts(folder, counts)


def runner(cache, libs, configs, opts):
    def evaluate(a, b, c, d):
        ca, cb, cc, cd = (configs[w] for w in (a, b, c, d))
        source = libs
        parents = []
        if a == "DADA2":
            native = cache.block(
                "AB", [], ca, lambda f: prepare_native(f, libs, ca, opts)
            )
            parents = [native]
            source = []
            for i, group in enumerate(batches(libs)):
                filtered = native / "data" / str(i) / "out" / "filtered"
                for j, r in enumerate(group, 1):
                    source.append(
                        dict(
                            r,
                            Fastq1=filtered / f"{j}_F.fastq.gz",
                            Fastq2=filtered / f"{j}_R.fastq.gz" if r["Fastq2"] else "",
                        )
                    )
        mode = a if a in ("DADA2", "Swarm") else "vsearch"
        prep = {k: ca[k] for k in ("min_overlap", "max_diffs", "max_ee") if k in ca}
        pa = cache.block(
            "A",
            parents,
            dict(mode=mode, **prep),
            lambda f: prepare_reads(f, source, mode, prep, opts),
        )
        merged = {
            r["Accession"]: pa / "data" / f"merged{i}.fq"
            if r["Fastq2"]
            else Path(r["Fastq1"])
            for i, r in enumerate(source)
        }
        filtered = (
            {s: pa / "data" / f"filtered{i}.fq" for i, s in enumerate(merged)}
            if mode == "vsearch"
            else merged
        )
        if b == "DADA2":
            pb = (
                native
                if a == b
                else cache.block(
                    "B",
                    [pa],
                    dict(single=cb["pool"], purpose=DIAGNOSTIC),
                    lambda f: infer_single(f, libs, filtered, cb, opts, a == "Swarm"),
                )
            )
        else:
            discovery = {
                k: cb[k]
                for k in ("minsize", "alpha", "singletons", "identity", "fastidious")
                if k in cb
            }
            pb = cache.block(
                "B",
                [pa],
                dict(method=b, **discovery),
                lambda f: discover(f, filtered, b, cb, opts),
            )
        method = cc.get("chimera", "uchime_denovo")
        if method == "by_pool":
            method = "pooled" if cc["pool"] == "pooled" else "consensus"
        pc = cache.block(
            "C", [pb], method, lambda f: chimera(f, pb / "data", method, opts)
        )
        settings = {"method": "Swarm" if b == d == "Swarm" else "own"}
        if d in ("UNOISE", "OTU"):
            settings = dict(
                method="map",
                identity=cd.get("identity", cd.get("assignment_identity")),
                assignment_search=cd["assignment_search"],
                mapping_input=cd["mapping_input"],
            )
        paths = filtered if settings.get("mapping_input") == "filtered" else merged
        pd = cache.block(
            "D",
            [pc, pa],
            settings,
            lambda f: count(f, pc / "data", pb / "data", paths, settings, opts),
        )
        return load_counts(pd / "data"), (pa.name, pb.name, pc.name, pd.name)

    return evaluate


def project(counts, start, stop, sequences=None):
    projected = {}
    for sample, row in counts.items():
        result = Counter()
        for seq, n in row.items():
            region = seq[start:stop].upper()
            if len(region) == stop - start and not set(region) - set("ACGT"):
                feature = "SR-" + hashlib.sha256(region.encode()).hexdigest()[:12]
                if (
                    sequences is not None
                    and sequences.setdefault(feature, region) != region
                ):
                    raise ValueError("Conflicting shared sequence for " + feature)
                result[feature] += n
        if not result:
            raise ValueError(
                f"No assigned reads for {sample}. Relative abundance is undefined."
            )
        projected[sample] = result
    return projected


def paths(left, right):
    for order in ORDERS:
        state = dict.fromkeys(STEPS, left)
        states = [tuple(state.values())]
        for step in order:
            state[step] = right
            states.append(tuple(state.values()))
        yield order, states


UNMEASURABLE = "cannot be measured in this order"


def merged_dada(state, paired):
    return paired and state[0] != "DADA2" and state[1] == "DADA2"


def effect_summary(values, flagged):
    available = [v for v in values.values() if v is not None]
    low, high = min(available), max(available)
    missing = [order for order, v in values.items() if v is None]
    if missing:
        note = f"{missing[0]} {UNMEASURABLE}"
    elif high - low > 5 + 1e-12:
        note = "depends on the other steps"
    else:
        note = ""
    flagged_values = {values[o] for o in flagged if values[o] is not None}
    return dict(
        ABCD_pct=values["ABCD"],
        DCBA_pct=values["DCBA"],
        average_pct=math.fsum(available) / len(available),
        lowest_pct=low,
        highest_pct=high,
        note=note,
        ABCD_dada2_on_merged="ABCD" in flagged,
        DCBA_dada2_on_merged="DCBA" in flagged,
        average_dada2_on_merged=bool(flagged_values),
        lowest_dada2_on_merged=low in flagged_values,
        highest_dada2_on_merged=high in flagged_values,
    )


def compare(pair, results, *, paired=True):
    """Use one feature union across both paths, including transient sequences."""
    left, right = pair
    features = sorted(
        {f for matrix in results.values() for row in matrix.values() for f in row}
    )
    for sample in results[(left,) * 4]:
        effects = defaultdict(dict)
        flagged = defaultdict(set)
        for order, states in paths(left, right):
            rows = [results[state][sample] for state in states]
            totals = [sum(row.values()) for row in rows]
            if not all(totals):
                raise ValueError(f"Zero assigned reads for {sample}")
            for i, step in enumerate(order):
                transition = states[i : i + 2]
                # Swarm's support filter can only act on its own seeds.
                unavailable = step == "D" and any(
                    state[3] == "Swarm" and state[1] != "Swarm" for state in transition
                )
                pre, post = (merged_dada(state, paired) for state in transition)
                if pre or post:
                    flagged[step].add(order)
                moves = []
                for feature in features:
                    before = rows[i][feature] / totals[i]
                    after = rows[i + 1][feature] / totals[i + 1]
                    moves.append(abs(after - before))
                    yield (
                        "change",
                        dict(
                            workflow_from=left,
                            workflow_to=right,
                            sample=sample,
                            feature=feature,
                            order=order,
                            position=i + 1,
                            step=step,
                            before=before,
                            after=after,
                            change=None if unavailable else after - before,
                            purpose=DIAGNOSTIC,
                            before_dada2_on_merged=pre,
                            after_dada2_on_merged=post,
                            change_dada2_on_merged=pre or post,
                            note=UNMEASURABLE if unavailable else "",
                        ),
                    )
                effects[step][order] = None if unavailable else 50 * math.fsum(moves)
        for step in STEPS:
            yield (
                "effect",
                dict(
                    workflow_from=left,
                    workflow_to=right,
                    sample=sample,
                    step=step,
                    name=STEPS[step],
                    **effect_summary(effects[step], flagged[step]),
                ),
            )


def merged_lookup(directory, sequences, threads):
    """Use the study's main-run centroids even for sequences unique to a swap."""
    saved = directory / "merged_map.tsv"
    abundance = Counter()
    peak = Counter()
    original = {}
    if saved.exists():
        for row in tables.rows(saved):
            if float(row["main_reads"]):
                abundance[row["feature"]] = float(row["main_reads"])
                peak[row["feature"]] = float(
                    row.get("max_pipeline_reads", row["main_reads"])
                )
                original[row["feature"]] = row["representative"]
    else:
        main = {
            r["run"]
            for r in tables.rows(directory / "design.tsv")
            if r["role"] == "choice"
        }
        totals = defaultdict(Counter)
        for row in tables.rows(directory / "counts.tsv"):
            f = row["feature"]
            if (
                row["run"] in main
                and row["stage"] == "final"
                and f in sequences
                and int(row["count"])
            ):
                abundance[f] += int(row["count"])
                totals[row["run"]][f] += int(row["count"])
        for total in totals.values():
            peak |= total
    if not abundance or abundance.keys() - sequences.keys():
        raise ValueError("Missing main sequences for the 97% comparison")
    mapping = resolution.cluster(sequences, abundance, threads, peak)
    if any(mapping[f] != rep for f, rep in original.items()):
        raise ValueError("97% centroids disagree with the original report")
    return mapping


def merge_counts(matrix, mapping):
    merged = {}
    for sample, row in matrix.items():
        result = merged[sample] = Counter()
        for f, n in row.items():
            result[mapping[f]] += n
    return merged


def write_comparisons(root, comparisons, paired, mapping=None):
    prefix = "merged_" if mapping is not None else ""
    effects = []

    def changes():
        for pair, states in comparisons.items():
            if mapping is not None:
                states = {
                    state: merge_counts(matrix, mapping)
                    for state, matrix in states.items()
                }
            for kind, row in compare(pair, states, paired=paired):
                if kind == "effect":
                    effects.append(row)
                else:
                    yield row

    count = tables.write_rows(root / (prefix + "step_changes.tsv"), changes())
    tables.write_rows(root / (prefix + "step_effects.tsv"), effects)
    return count


def swaps(directory, inputs, output, cache=None):
    directory, inputs, output = map(
        lambda p: Path(p).resolve(), (directory, inputs, output)
    )
    if output.is_relative_to(inputs) or (
        cache and Path(cache).resolve().is_relative_to(inputs)
    ):
        raise ValueError("Choose an output and a cache outside the input directory")
    reports.verify(directory)
    lock = pipelines.read_json(directory / "run.lock.json", limit=64 * 1024 * 1024)
    if lock["inputs"] != pipelines.inventory({"inputs": inputs}):
        raise ValueError("Original FASTQ inputs do not match the verified run")
    opts = lock["options"]
    if not opts.get("workflows") or not (directory / "native_counts.tsv").is_file():
        raise ValueError("Use a normal FASTQ workflow report with native counts")
    if not (directory / "shared_regions.tsv").is_file():
        raise ValueError("Step swaps need a shared sequence window")
    configs = {}
    ids = {}
    for r in tables.rows(
        directory / "design.tsv", ["workflow", "role", "baseline", "configuration"]
    ):
        if (
            r["role"] in ("choice", "matched")
            and r["baseline"] == "True"
            and r["workflow"] in wf.NAMES[:4]
        ):
            name = r["workflow"]
            if name in configs:
                raise ValueError(
                    "Use a single native study with one baseline per workflow"
                )
            ids[r["run"]] = name
            configs[name] = {k: v[1] for k, v in json.loads(r["configuration"]).items()}
    pairs = [pair for pair in PAIRS if all(w in configs for w in pair)]
    if not pairs:
        raise ValueError("Need DADA2 and another supported workflow, or UNOISE and OTU")
    status = {r["run"]: r["status"] for r in tables.rows(directory / "run_status.tsv")}
    if any(status.get(run) != "finished" for run in ids):
        raise ValueError("Step swaps require finished standard pipelines")
    windows = {
        (int(r["start"]) - 1, int(r["end"]))
        for r in tables.rows(directory / "shared_regions.tsv")
    }
    if len(windows) != 1:
        raise ValueError("A single shared sequence window is required")
    window = windows.pop()
    normal = defaultdict(lambda: defaultdict(Counter))
    for r in tables.rows(directory / "native_counts.tsv"):
        if (
            r["run"] in ids
            and r["stage"] == "final"
            and r["feature"] not in ("Lost", "Unassigned")
        ):
            normal[ids[r["run"]]][r["sample"]][r["feature"]] += int(r["count"])
    env = sensitivity.runtime(dict(vsearch=True, dada2="DADA2" in configs))
    env.update(extra.versions(dict(swarm="Swarm" in configs)))
    if (inputs / "primers.tsv").exists():
        env["cutadapt"] = preparation.tool_version("cutadapt")
    context = dict(
        sampling=reads.fingerprint(directory / "sampling.tsv"),
        inputs=lock["inputs"],
        environment=env,
        threads=opts["threads"],
        seed=opts["seed"],
    )
    with tools.workdir(output) as root:
        blocks = Cache(Path(cache) if cache else root / "cache", context)

        def prepare(folder):
            if (inputs / "primers.tsv").exists():
                libs = preparation.trim(inputs, folder, opts["threads"])
            else:
                libs = list(reads.inventory(inputs))
            info = {r["sample"]: r for r in tables.rows(directory / "sampling.tsv")}
            inventory = [
                dict(available=int(info[r["Accession"]]["available"])) for r in libs
            ]
            for r in libs:
                r["batch"] = info[r["Accession"]]["sequencing_run"]
            source = wf.prepared(
                libs, inventory, dict(opts, no_workflow_splits=True), folder
            )["choice"]
            for r in source:
                for key in ("Fastq1", "Fastq2"):
                    if r[key]:
                        r[key] = Path(r[key]).name
            (folder / "source.json").write_text(json.dumps(source))

        parent = blocks.block("input", [], {}, prepare) / "data"
        libs = json.loads((parent / "source.json").read_text())
        for r in libs:
            for key in ("Fastq1", "Fastq2"):
                if r[key]:
                    r[key] = parent / r[key]
        paired = bool(libs[0]["Fastq2"])
        evaluate = runner(blocks, libs, configs, opts)
        sequences = {
            r["feature"]: r["sequence"].upper()
            for r in tables.rows(directory / "shared_regions.tsv")
        }
        evaluated = {}
        comparisons = {}
        audit = []
        for pair in pairs:
            states = comparisons[pair] = {}
            for order, path in paths(*pair):
                for index, state in enumerate(path):
                    if state not in evaluated:
                        native, keys = evaluate(*state)
                        if len(set(state)) == 1 and native != normal[state[0]]:
                            raise ValueError(
                                f"{state[0]} endpoint differs from the verified native counts"
                            )
                        evaluated[state] = (project(native, *window, sequences), keys)
                    states[state], keys = evaluated[state]
                    audit.append(
                        dict(
                            workflow_from=pair[0],
                            workflow_to=pair[1],
                            order=order,
                            position=index,
                            dada2_on_merged=merged_dada(state, paired),
                            **dict(zip(STEPS, state)),
                            **{k + "_hash": v for k, v in zip(STEPS, keys)},
                            purpose=DIAGNOSTIC
                            if 0 < index < 4
                            else "verified baseline",
                        )
                    )
        mapping = merged_lookup(directory, sequences, opts["threads"])
        tables.write_rows(
            root / "merged_step_map.tsv",
            (dict(feature=f, representative=mapping[f]) for f in sorted(mapping)),
        )
        n = write_comparisons(root, comparisons, paired)
        merged_n = write_comparisons(root, comparisons, paired, mapping)
        tables.write_rows(root / "step_paths.tsv", audit)
        (root / "context.json").write_text(json.dumps(context, indent=2))
        return dict(
            output=str(root),
            pairs=len(pairs),
            changes=n,
            merged_changes=merged_n,
            blocks_built=blocks.built,
            blocks=len(blocks.seen),
        )
