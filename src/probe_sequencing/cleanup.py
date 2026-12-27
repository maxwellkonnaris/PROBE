"""Shared post-count operations. No FASTQ tools run in this module."""

import math
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

from . import tables
from .workflows import invoke


def negative_samples(folder):
    path = folder / "negatives.tsv"
    return (
        {r["sample"] for r in tables.rows(path, ["sample"])}
        if path.is_file()
        else set()
    )


def preflight(folder, selected, levels, opts, libs):
    missing = []
    programs = {
        "DADA2": ["Rscript"],
        "UNOISE": ["vsearch"],
        "OTU": ["vsearch"],
        "Swarm": ["swarm", "vsearch"],
        "mothur": ["mothur", "vsearch"],
        "Deblur": ["qiime", "biom", "vsearch"],
    }
    active = defaultdict(set)
    for r in levels:
        if r["tier"] in ("main", "comparison") or opts.get("include_candidates"):
            active[r["setting"], r["value"]].add(r["workflow"])
    shared = ", ".join(selected)
    for w in selected:
        for exe in programs[w]:
            if not shutil.which(exe):
                missing.append(f"{w} needs {exe}")
        if w == "mothur":
            for name in ("mothur.tsv", "alignment.fasta.gz"):
                if not (folder / name).is_file():
                    missing.append(f"mothur needs {name}")
        if w == "Deblur" and shutil.which("qiime"):
            for plugin, command in [
                ("quality-filter", "q-score"),
                ("deblur", "denoise-16S"),
            ]:
                if subprocess.run(
                    ["qiime", plugin, command, "--help"], capture_output=True
                ).returncode:
                    missing.append(f"Deblur needs qiime {plugin} {command}")
    if (folder / "primers.tsv").is_file() and not shutil.which("cutadapt"):
        missing.append(shared + " need cutadapt")
    if active["lulu", "defaults"] and not shutil.which("vsearch"):
        missing.append("Optional LULU comparison needs vsearch")
    packages = {}
    if "DADA2" in selected:
        packages["dada2"] = "DADA2"
    if opts.get("taxonomy_refs") or any((folder / n).is_file() for n in ("genus.fa", "genus.fa.gz")):
        packages["dada2"] = shared
    if active["lulu", "defaults"]:
        packages["lulu"] = "Optional LULU comparisons"
    if (folder / "negatives.tsv").is_file():
        packages["decontam"] = shared
        controls = {
            r["sample"] for r in tables.rows(folder / "negatives.tsv", ["sample"])
        }
        if not controls or not controls < {lib["Accession"] for lib in libs}:
            raise ValueError(
                "negatives.tsv must name known controls and leave biological samples."
            )
    if opts.get("remove_archaea") and not any(k == "non_target" for k, v in active):
        missing.append(
            shared + " need taxonomy.tsv or genus.fa[.gz] for --remove-archaea"
        )
    if packages:
        if not shutil.which("Rscript"):
            for package, owners in packages.items():
                missing.append(owners + " need Rscript for " + package)
        else:
            result = subprocess.run(
                [
                    "Rscript",
                    "--vanilla",
                    "-e",
                    'for(p in commandArgs(TRUE)) if(!length(find.package(p,quiet=TRUE))) cat(p,"\\n")'
                    if opts.get("plan_only")
                    else 'for(p in commandArgs(TRUE)) if(!requireNamespace(p, quietly=TRUE)) cat(p,"\\n"); if("dada2" %in% loadedNamespaces() && !"makeBinnedQualErrfun" %in% getNamespaceExports("dada2")) cat("no-binned\\n")',
                    *packages,
                ],
                capture_output=True,
                text=True,
            )
            if result.returncode:
                missing.append(
                    shared + " cannot check R packages: " + result.stderr[-300:]
                )
            for p in result.stdout.split():
                if p in packages:
                    missing.append(f"{packages[p]} need R package {p}")
                if p == "no-binned" and any(
                    lib.get("bins", "auto").replace("auto", "").strip("/")
                    for lib in libs
                ):
                    print(
                        "Warning: DADA2 makeBinnedQualErrfun unavailable. Using the standard error model.",
                        file=sys.stderr,
                    )
    if opts.get("plan_only"):
        if (
            set(selected).intersection({"UNOISE", "OTU", "Swarm"})
            and not (folder / "chimera.fa").is_file()
        ):
            missing.append(
                "Optional chimera.fa not supplied. Reference screening omitted."
            )
        for message in missing:
            print(message, file=sys.stderr)
        return missing
    optional = [m for m in missing if m.startswith("Optional LULU")]
    missing = [m for m in missing if m not in optional]
    if missing:
        raise ValueError(
            "Missing requirements: "
            + "; ".join(missing)
            + ". Supply them or restrict workflows with --only."
        )
    if "mothur" in selected:
        from .extra_workflows import mothur_settings

        mothur_settings(folder)
    return optional


def taxonomy(folder, features, tmp, opts):
    manual = folder / "taxonomy.tsv"
    if manual.is_file():
        return {
            r["feature"]: r["lineage"]
            for r in tables.rows(manual, ["feature", "lineage"])
        }
    ref = next(
        folder / n for n in ("genus.fa.gz", "genus.fa") if (folder / n).is_file()
    )
    (tmp / "seqs").write_text("\n".join(sorted(features)) + "\n")
    invoke(
        [
            "Rscript",
            "--vanilla",
            "-e",
            """
        args <- commandArgs(TRUE)
        set.seed(as.integer(args[2]))
        x <- dada2::assignTaxonomy(readLines("seqs"),args[1],multithread=as.integer(args[3]))
        y <- apply(x,1,function(r) paste(na.omit(r),collapse=";"))
        write.table(data.frame(feature=rownames(x),lineage=y),"lineage.tsv",sep="\\t",quote=FALSE,row.names=FALSE)
    """,
            ref,
            opts["seed"],
            opts["threads"],
        ],
        tmp,
    )
    return {r["feature"]: r["lineage"] for r in tables.rows(tmp / "lineage.tsv")}


def exclude(lineage, mode, remove_archaea):
    text = lineage.lower().strip()
    if "archaea" in text:
        return remove_archaea
    if mode == "keep":
        return False
    return (
        "chloroplast" in text
        or "mitochondri" in text
        or (
            mode == "extended"
            and (
                not text
                or "eukary" in text
                or text.split(";")[0] in {"unknown", "unassigned", "unclassified"}
            )
        )
    )


def uncross(counts, libs, rate):
    # Edgar's UNCROSS2 score with k=1 and tmin=0.1, evaluated without exp overflow.
    batches = defaultdict(list)
    for lib in libs:
        batches[lib["batch"]].append(lib["Accession"])
    for samples in batches.values():
        totals = Counter()
        for s in samples:
            totals.update(counts[s])
        for s in samples:
            for seq, n in list(counts[s].items()):
                if n <= math.log(19) * rate * totals[seq] / len(samples):
                    del counts[s][seq]


def r_filter(counts, mode, opts, tmp):
    features = sorted(set().union(*counts.values()))
    if not features or (mode == "lulu" and len(features) < 2):
        return counts
    names = list(counts)
    tables.write_rows(
        tmp / "input.tsv",
        (
            dict(feature=f, **{f"S{i}": counts[s][f] for i, s in enumerate(names)})
            for f in features
        ),
    )
    if mode == "lulu":
        (tmp / "features.fa").write_text("".join(f">{f}\n{f}\n" for f in features))
        invoke(
            [
                "vsearch",
                "--usearch_global",
                "features.fa",
                "--db",
                "features.fa",
                "--self",
                "--id",
                "0.84",
                "--iddef",
                1,
                "--userout",
                "matches",
                "--userfields",
                "query+target+id",
                "--maxaccepts",
                0,
                "--query_cov",
                "0.9",
                "--maxhits",
                10,
                "--threads",
                opts["threads"],
            ],
            tmp,
        )
        if not (tmp / "matches").stat().st_size:
            return counts
        code = 'x <- lulu::lulu(x,read.table("matches",header=FALSE,colClasses=c("character","character","numeric")))$curated_table'
        args = []
    else:
        controls = {
            r["sample"] for r in tables.rows(opts["study_folder"] / "negatives.tsv")
        }
        if not any(sum(counts[s].values()) for s in controls):
            print(
                f"{opts.get('run', '')}: decontam not estimable. All negative controls have zero counts. Counts unchanged.",
                file=sys.stderr,
            )
            return counts
        args = [mode, *[int(s in controls) for s in names]]
        code = """
        a <- commandArgs(TRUE)
        flags <- decontam::isContaminant(t(as.matrix(x)),method="prevalence",
                    neg=as.logical(as.integer(a[-1])),threshold=as.numeric(a[1]),normalize=FALSE)
        x <- x[!flags$contaminant,,drop=FALSE]
        """
    invoke(
        [
            "Rscript",
            "--vanilla",
            "-e",
            """x <- read.delim("input.tsv",row.names=1,check.names=FALSE)
    """
            + code
            + """
    write.table(data.frame(feature=rownames(x),x,check.names=FALSE),"result.tsv",sep="\\t",row.names=FALSE,quote=FALSE)
    """,
            *args,
        ],
        tmp,
    )
    result = {s: Counter() for s in names}
    for row in tables.rows(tmp / "result.tsv"):
        for i, s in enumerate(names):
            n = int(row[f"S{i}"])
            if n:
                result[s][row["feature"]] = n
    return result


def apply(original, libs, cfg, opts):
    counts = {s: Counter(c) for s, c in original.items()}
    stages = {s: {} for s in counts}

    def record(step):
        for s, c in counts.items():
            stages[s][step] = sum(c.values())

    from .stages import clean

    def targets(counts):
        features = set().union(*counts.values())
        lineages = opts.setdefault("lineages", {})
        unseen = features - lineages.keys()
        if unseen:
            with TemporaryDirectory() as t:
                found = taxonomy(opts["study_folder"], unseen, Path(t), opts)
            lineages.update({f: found.get(f, "") for f in unseen})
        for c in counts.values():
            for seq in list(c):
                if exclude(
                    lineages.get(seq, ""),
                    cfg["non_target"],
                    opts.get("remove_archaea", False),
                ):
                    del c[seq]
        return counts

    def filter_r(data, mode):
        with TemporaryDirectory() as t:
            return r_filter(data, mode, opts, Path(t))

    def correct(data):
        uncross(data, libs, float(cfg["uncross2"]))
        return data

    if "non_target" in cfg:
        counts = clean("non_target", cfg["non_target"], counts, targets)
        record("non_target")
    if "decontam" in cfg:
        counts = clean(
            "decontam",
            cfg["decontam"],
            counts,
            lambda data: filter_r(data, cfg["decontam"]),
        )
        record("decontam")
    if cfg.get("uncross2", "off") != "off":
        counts = clean("uncross2", cfg["uncross2"], counts, correct)
        record("uncross2")
    if cfg.get("lulu") == "defaults":
        counts = clean("lulu", "defaults", counts, lambda data: filter_r(data, "lulu"))
        record("lulu")
    return counts, stages
