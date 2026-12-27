"""Adapters for explicitly requested local executables."""

import csv
import gzip
import math
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

from . import reads, tables
from .workflows import invoke, reference_screen, screen_length


def versions(opts):
    env = {}
    for flag, tools in [
        ("mothur", ["mothur"]),
        ("deblur", ["qiime", "biom"]),
        ("swarm", ["swarm"]),
    ]:
        if not opts.get(flag):
            continue
        for tool in tools:
            exe = shutil.which(tool)
            if not exe:
                raise ValueError(f"Install {tool} or omit --{flag}")
            with TemporaryDirectory() as tmp:
                run = subprocess.run(
                    [exe, "info" if tool == "qiime" else "--version"],
                    cwd=tmp,
                    capture_output=True,
                    text=True,
                )
            if run.returncode:
                raise ValueError(f"Could not identify {tool}")
            env[tool] = (run.stdout or run.stderr).strip()[:3000]
            env[tool + "_sha256"] = reads.fingerprint(exe)
    return env


def fasta(path):
    seqs = {}
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            key = line[1:].split()[0].split(";")[0]
            seqs[key] = ""
        elif line:
            seqs[key] += line.strip().upper().replace("-", "").replace(".", "")
    return seqs


ERROR_PROB = tuple(10 ** ((33 - code) / 10) for code in range(127))


def prepare_swarm(libs, opts, tmp, cfg=None):
    cfg = cfg or {}
    pooled = Counter()
    best_error = {}
    samples = {}
    stages = {}
    for i, lib in enumerate(libs):
        name = lib["Accession"]
        path = lib["Fastq1"]
        stages[name] = {}
        if lib["Fastq2"]:
            merged = tmp / f"merged{i}.fq"
            invoke(
                [
                    "vsearch",
                    "--fastq_mergepairs",
                    path,
                    "--reverse",
                    lib["Fastq2"],
                    "--fastq_maxdiffs",
                    cfg.get("max_diffs", "10"),
                    "--fastqout",
                    merged,
                    "--threads",
                    opts["threads"],
                ],
                tmp,
            )
            path = screen_length(merged, cfg)
            stages[name]["merged"] = (
                sum(1 for _ in reads.records(path)) if path.stat().st_size else 0
            )
        samples[name] = path
        if not stages[name].get("merged", 1):
            continue
        for _, seq, quality in reads.records(path):
            seq = seq.upper()
            if set(seq) - set(b"ACGT"):
                continue
            key = seq.decode()
            pooled[key] += 1
            error = math.fsum(ERROR_PROB[q] for q in quality) / len(seq)
            best_error[key] = min(best_error.get(key, 1.0), error)
    return pooled, best_error, samples, stages


def swarm_seeds(pooled, cfg, opts, tmp):
    seqs = sorted(pooled, key=lambda s: (-pooled[s], s))
    with (tmp / "unique.fa").open("w") as f:
        for i, seq in enumerate(seqs):
            f.write(f">{i};size={pooled[seq]};\n{seq}\n")
    args = [
        "swarm",
        "-d",
        1,
        "-z",
        "-t",
        opts["threads"],
        "-o",
        "clusters",
        "-w",
        "seeds.fa",
    ]
    if cfg["fastidious"] == "on":
        args.append("-f")
    invoke([*args, "unique.fa"], tmp)
    return seqs


def swarm(libs, cfg, opts, tmp, assign):
    pooled, best_error, samples, stages = prepare_swarm(libs, opts, tmp, cfg)
    counts = {s: Counter() for s in samples}
    if not pooled:
        return counts, stages
    seqs = swarm_seeds(pooled, cfg, opts, tmp)
    invoke(
        [
            "vsearch",
            "--uchime_denovo",
            "seeds.fa",
            "--nonchimeras",
            "clean.fa",
            "--threads",
            opts["threads"],
        ],
        tmp,
    )
    seeds = fasta(tmp / reference_screen(cfg, opts, tmp))
    mapping = {}
    for line in (tmp / "clusters").read_text().splitlines():
        members = [v.split(";")[0] for v in line.split()]
        if members[0] in seeds:
            for i in members:
                mapping[seqs[int(i)]] = seeds[members[0]]
    for name, path in samples.items():
        if not stages[name].get("merged", 1):
            continue
        for label, seq, _ in reads.records(path):
            target = mapping.get(seq.decode().upper())
            if target:
                counts[name][target] += 1

    totals, spread = Counter(), Counter()
    for row in counts.values():
        totals.update(row)
        spread.update(row.keys())
    for name, row in counts.items():
        stage = stages[name]
        stage["nonchimeric"] = sum(row.values())
        for target in list(row):
            if best_error[target] > 0.0002:
                del row[target]
        stage["seed_quality"] = sum(row.values())
        for target in list(row):
            if (
                cfg.get("support") != "all"
                and totals[target] < 3
                and spread[target] < 2
            ):
                del row[target]
        stage["cluster_support"] = sum(row.values())
        if assign and row:
            for label, seq, _ in reads.records(samples[name]):
                target = mapping.get(seq.decode().upper())
                if target in row:
                    assign(name, int(label), target)
    return counts, stages


def coverage_cut(lengths):
    required = (9 * sum(lengths.values()) + 9) // 10
    seen = 0
    for length, n in sorted(lengths.items(), reverse=True):
        seen += n
        if seen >= required:
            return length
    raise ValueError("No merged reads available for Deblur")


def deblur(libs, cfg, opts, tmp):
    paths = []
    lengths = Counter()
    stages = {}
    for i, lib in enumerate(libs):
        sample = lib["Accession"]
        stages[sample] = {}
        path = Path(lib["Fastq1"])
        if cfg.get("input") == "merged":
            path = tmp / f"merged{i}.fq"
            invoke(
                [
                    "vsearch",
                    "--fastq_mergepairs",
                    lib["Fastq1"],
                    "--reverse",
                    lib["Fastq2"],
                    "--fastqout",
                    path,
                    "--fastq_minovlen",
                    10,
                    "--fastq_maxdiffs",
                    cfg["max_diffs"],
                    "--fastq_qmax",
                    93,
                    "--threads",
                    opts["threads"],
                ],
                tmp,
            )
            path = screen_length(path, cfg)
        if cfg["trim_length"].startswith("90%"):
            size = (
                Counter(len(seq) for _, seq, _ in reads.records(path))
                if path.stat().st_size
                else Counter()
            )
            if not size:
                raise ValueError(f"No reads for Deblur in {sample}")
            if cfg["input"] == "merged":
                stages[sample]["merged"] = sum(size.values())
            lengths.update(size)
        paths.append(str(path.resolve()))
    cut = cfg["trim_length"]
    if lengths:
        key = tuple(
            cfg.get(k) for k in ("primers", "input", "max_diffs", "merged_length")
        )
        cut = opts.setdefault("deblur_cuts", {}).setdefault(key, coverage_cut(lengths))
        cut -= 10 if cfg["trim_length"].endswith("-10") else 0
        if cut <= 0:
            raise ValueError("Deblur cut must be positive")
        opts.setdefault("trim_log", []).append(
            dict(run=opts.get("run", ""), input=cfg["input"], trim_length=cut)
        )

    names = {f"S{i}": lib["Accession"] for i, lib in enumerate(libs)}
    tables.write_rows(
        tmp / "manifest.tsv",
        (
            {"sample-id": f"S{i}", "absolute-filepath": paths[i]}
            for i, lib in enumerate(libs)
        ),
    )

    def qiime(*args):
        invoke(["qiime", *args], tmp)

    qiime(
        "tools",
        "import",
        "--type",
        "SampleData[SequencesWithQuality]",
        "--input-path",
        "manifest.tsv",
        "--input-format",
        "SingleEndFastqManifestPhred33V2",
        "--output-path",
        "reads.qza",
    )
    qiime(
        "quality-filter",
        "q-score",
        "--i-demux",
        "reads.qza",
        "--o-filtered-sequences",
        "filtered.qza",
        "--o-filter-stats",
        "quality.qza",
    )
    qiime(
        "deblur",
        "denoise-16S",
        "--i-demultiplexed-seqs",
        "filtered.qza",
        "--p-trim-length",
        cut,
        "--p-min-reads",
        cfg["min_reads"],
        "--p-min-size",
        2,
        "--p-jobs-to-start",
        opts["threads"],
        "--o-table",
        "table.qza",
        "--o-representative-sequences",
        "sequences.qza",
        "--o-stats",
        "stats.qza",
    )
    for name in ("table", "sequences"):
        qiime("tools", "export", "--input-path", name + ".qza", "--output-path", name)
    invoke(
        [
            "biom",
            "convert",
            "-i",
            "table/feature-table.biom",
            "-o",
            "counts.tsv",
            "--to-tsv",
        ],
        tmp,
    )
    seqs = fasta(tmp / "sequences/dna-sequences.fasta")
    counts = {name: Counter() for name in names.values()}
    with (tmp / "counts.tsv").open() as f:
        reader = csv.reader(
            (line for line in f if not line.startswith("# Constructed")), delimiter="\t"
        )
        columns = next(reader)[1:]
        for feature, *row in reader:
            for s, n in zip(columns, row, strict=True):
                value = float(n)
                if not value.is_integer() or value < 0:
                    raise ValueError("Deblur must return nonnegative integer counts")
                if value:
                    counts[names[s]][seqs[feature]] += int(value)
    return counts, stages


def mothur_settings(folder):
    for name in ["mothur.tsv", "alignment.fasta.gz"]:
        if not (folder / name).is_file():
            raise ValueError(
                f"Missing {name} for the mothur MiSeq workflow. See docs/sensitivity.md"
            )
    rows = list(tables.rows(folder / "mothur.tsv", ["start", "end", "max_length"]))
    if len(rows) != 1:
        raise ValueError("Specify one alignment window in mothur.tsv")
    start, end, limit = (int(rows[0][k]) for k in ("start", "end", "max_length"))
    if not 0 < start < end or limit < 50:
        raise ValueError("Invalid mothur alignment window or length cap")
    return start, end, limit


def mothur_totals(path):
    totals = Counter()
    with path.open() as f:
        groups = {}
        for header in f:
            if not header.startswith("#"):
                break
            if header[1:2].isdigit():
                groups = dict(pair.split(",", 1) for pair in header[1:].split())
        names = header.split()[2:]
        for line in f:
            for i, value in enumerate(line.split()[2:]):
                if "," in value:
                    index, value = value.split(",")
                    totals[groups[index]] += int(value)
                else:
                    totals[names[i]] += int(value)
    return totals


def mothur_representatives(tmp):
    """Restore the original coordinates after clustering the filtered alignment."""
    names = {}
    with next(tmp.glob("*.rep.fasta")).open() as source:
        for line in source:
            if not line.startswith(">"):
                continue
            header = line[1:].split(maxsplit=1)
            label = (
                re.search(r"\bOtu[0-9]+\b", header[1], re.I)
                if len(header) == 2
                else None
            )
            if not label:
                raise ValueError(
                    "Missing mothur representative name or OTU identifier: "
                    + line.strip()
                )
            names[label.group().lower()] = header[0]
    path = tmp / "study.trim.contigs.fasta"
    if not path.is_file():
        raise ValueError(f"Missing mothur contigs file: {path.name}")
    wanted = set(names.values())
    sequences = {}
    current = None
    with path.open() as source:
        for line in source:
            if line.startswith(">"):
                header = line[1:].split()
                if not header:
                    raise ValueError(f"Missing mothur read name in {path.name}")
                current = header[0]
                if current in wanted:
                    sequences[current] = ""
            elif current in wanted:
                sequences[current] += line.strip().upper()
    for name in sorted(wanted):
        if not sequences.get(name):
            raise ValueError(
                f"Missing mothur representative read {name} in {path.name}"
            )
    return {otu: sequences[name] for otu, name in names.items()}


def mothur(libs, cfg, opts, tmp, folder):
    start, end, limit = mothur_settings(folder)
    with (
        gzip.open(folder / "alignment.fasta.gz") as src,
        (tmp / "alignment.fasta").open("wb") as out,
    ):
        shutil.copyfileobj(src, out)
    minlen = ""
    if cfg.get("merged_length", "off") != "off":
        low, high = map(int, cfg["merged_length"].split(":"))
        minlen = f",minlength={low}"
        limit = min(limit, high)
    cutoff = cfg["cutoff"]
    names = {}
    with (tmp / "study.files").open("w") as files:
        for i, lib in enumerate(libs):
            names[f"S{i}"] = lib["Accession"]
            files.write(f"S{i}\tF{i}.fastq\tR{i}.fastq\n")
            for mate, side in enumerate("FR", 1):
                with (tmp / f"{side}{i}.fastq").open("wb") as fh:
                    for label, seq, q in reads.records(lib[f"Fastq{mate}"]):
                        fh.write(b"@S%d_%s\n%s\n+\n%s\n" % (i, label, seq, q))
    commands = [
        f"set.seed(seed={opts['seed']})",
        f"make.contigs(file=study.files,processors={opts['threads']})",
        f"screen.seqs(fasta=current,count=current,maxambig=0,maxlength={limit},maxhomop={cfg['maxhomop']}{minlen})",
        "unique.seqs(fasta=current,count=current)",
        "align.seqs(fasta=current,reference=alignment.fasta)",
        f"screen.seqs(fasta=current,count=current,start={start},end={end})",
        "filter.seqs(fasta=current,vertical=T,trump=.)",
        "unique.seqs(fasta=current,count=current)",
        f"pre.cluster(fasta=current,count=current,diffs={int(cfg['diffs'])})",
        f"chimera.vsearch(fasta=current,count=current,dereplicate={cfg['dereplicate']},vsearch={Path(shutil.which('vsearch')).resolve()})",
        f"dist.seqs(fasta=current,cutoff={cutoff})",
        f"cluster(column=current,count=current,cutoff={cutoff},method=opti)",
        f"make.shared(list=current,count=current,label={cutoff})",
        "get.oturep(list=current,count=current,fasta=current,method=abundance)",
    ]
    (tmp / "commands.batch").write_text("\n".join(commands) + "\n")
    proc = subprocess.run(
        ["mothur", "commands.batch"],
        cwd=tmp,
        text=True,
        capture_output=True,
        errors="replace",
    )
    errors = [s for s in proc.stdout.splitlines() if "[ERROR]" in s]
    if proc.returncode or errors or not list(tmp.glob("*.rep.fasta")):
        tail = " ".join(
            (proc.stdout.strip()[-500:] + " " + proc.stderr.strip()[-500:]).split()
        )
        raise ValueError(
            f"mothur exit code {proc.returncode}. {' '.join(errors[:2])} Last output: {tail or 'no output'}"
        )
    reps = mothur_representatives(tmp)
    counts = {s: Counter() for s in names.values()}
    with next(tmp.glob("*.shared")).open() as f:
        features = f.readline().split()[3:]
        for line in f:
            _, sample, _, *row = line.split()
            for feature, n in zip(features, row, strict=True):
                if int(n):
                    if feature.lower() not in reps:
                        raise ValueError(f"Missing mothur representative for {feature}")
                    counts[names[sample]][reps[feature.lower()]] += int(n)
    stages = {s: {} for s in counts}
    for stage, suffix in [
        ("contigs", "study.contigs.count_table"),
        ("screened", "study.contigs.good.count_table"),
        ("aligned", "*.unique.good.filter.count_table"),
        ("preclustered", "*.precluster.count_table"),
        ("nonchimeric", "*.denovo.vsearch.count_table"),
    ]:
        path = next(tmp.glob(suffix), None)
        if path:
            totals = mothur_totals(path)
            for key, sample in names.items():
                stages[sample][stage] = totals[key]
    return counts, stages
