"""The Part 1 catalog. Source status and eligibility are independent."""

from . import tables

TUTORIAL = "https://benjjneb.github.io/dada2/tutorial.html"
NEON = (
    "https://rdrr.io/github/claraqin/neonMicrobe/f/vignettes/process-16s-sequences.Rmd"
)
FIERER = "https://github.com/amoliverio/dada2_fiererlab"
BIGDATA = "https://benjjneb.github.io/dada2/bigdata_paired.html"
FOLD1 = "https://docs.qiime2.org/2024.10/plugins/available/dada2/denoise-paired/"
FOLD4 = "https://github.com/benjjneb/dada2/issues/2207"
VSEARCH = "https://manpages.debian.org/testing/vsearch/vsearch.1.en.html"
MERGE5 = "https://drive5.com/usearch/manual/merge_options.html"
MERGE30 = "https://pmc.ncbi.nlm.nih.gov/articles/PMC6964864/"
VPIPE = "https://github.com/torognes/vsearch/wiki/VSEARCH-pipeline"
EASY = "https://github.com/YongxinLiu/EasyAmplicon/blob/master/pipeline_en.sh"
AU = "https://www.australianmicrobiome.com/protocols/16sanalysisworkflow/"
MAP = "https://drive5.com/usearch/manual/cmd_otutab.html"
OTU99 = "https://docs.qiime2.org/2024.10/tutorials/otu-clustering/"
SWARM = "https://github.com/frederic-mahe/swarm/wiki/Fred%27s-metabarcoding-pipeline"
SOP = "https://mothur.org/wiki/miseq_sop/"
DEREP = "https://mothur.org/wiki/chimera.vsearch/"
JOIN = "https://docs.qiime2.org/2024.10/tutorials/read-joining/"
MINIMUM = "https://docs.qiime2.org/2024.10/plugins/available/deblur/denoise-16S/"
DECONTAM = "https://benjjneb.github.io/decontam/vignettes/decontam_intro.html"
UNCROSS = "https://pipecraft2-manual.readthedocs.io/en/latest/postprocessing.html"
LULU = "https://github.com/tobiasgf/lulu"
CUTADAPT = "https://cutadapt.readthedocs.io/en/stable/guide.html"
MERGE = "https://rdrr.io/bioc/dada2/man/mergePairs.html"
POOLED = "https://rdrr.io/bioc/dada2/man/isBimeraDenovo.html"
CONSENSUS = "https://rdrr.io/bioc/dada2/man/isBimeraDenovoTable.html"
FASTIDIOUS = "https://manpages.debian.org/testing/swarm/swarm.1.en.html"
ORGANELLES = "https://itrop.pages.ird.fr/website/en/pages/tutorials/qiime/index.html"
MANUAL = "https://bioconductor.org/packages/release/bioc/manuals/dada2/man/dada2.pdf"

INDEX = {"unique-dual": "0.01", "combinatorial": "0.03", "single": "0.05"}
SOIL = "https://doi.org/10.1186/s12866-024-03432-z"
CLEANUP = ("non_target", "decontam", "uncross2", "lulu")


def catalog(w, folder, opts, paired, cuts):
    rows = []

    def add(key, value, url, reason, candidate=False, status=None):
        status = status or "sourced"
        if not url and status == "sourced":
            raise ValueError(f"Missing source for {w} / {key}")
        rows.append(
            dict(
                workflow=w,
                setting=key,
                value=str(value),
                reason=reason,
                source=url if status == "sourced" else status,
                source_type=status,
                source_url=url,
                tier="candidate" if candidate else "main",
            )
        )

    if (folder / "primers.tsv").is_file():
        add("primers", "discard:0.1", CUTADAPT, "Require the supplied primers.")
        add("primers", "keep:0.1", CUTADAPT, "Keep untrimmed reads.")
        add("primers", "discard:0.2", CUTADAPT, "More permissive error rate.", True)
    if paired and opts.get("length_range"):
        add("merged_length", "off", TUTORIAL, "No additional length screen.")
        add(
            "merged_length",
            opts["length_range"],
            TUTORIAL,
            "Inclusive primer-free length range.",
        )
    if w in ("mothur", "Deblur") and not paired:
        raise ValueError(
            f"{w} requires paired reads. Use --only to choose single-end workflows."
        )
    if paired and w not in ("DADA2", "mothur"):
        add("min_overlap", 10, VSEARCH, "VSEARCH minimum overlap.")
        for value, url in [(10, VSEARCH), (5, MERGE5), (30, MERGE30)]:
            add("max_diffs", value, url, "Maximum mismatches in the overlap.")
    if w == "DADA2":
        if not cuts:
            raise ValueError(
                "No feasible DADA2 cut. Check read lengths and expected overlap."
            )
        for cut in cuts:
            add(
                "truncation",
                cut,
                TUTORIAL + " " + BIGDATA,
                "Quality cut capped at typical length minus 10, ±20 or 40 shorter if +20 is infeasible.",
                status="PROBE rule",
            )
        for value, url in [
            ("2:2", TUTORIAL),
            ("1:1", FIERER),
            ("2:5", TUTORIAL),
            ("2:8", NEON),
        ][: 4 if paired else 2]:
            add(
                "max_ee",
                value if paired else value[0],
                url,
                "Expected errors per mate.",
            )
        add("trunc_q", 2, TUTORIAL, "Quality truncation threshold.")
        add("trunc_q", 11, BIGDATA, "Quality truncation threshold.")
        if paired:
            add("min_overlap", 12, MERGE, "Default overlap. Zero mismatches.")
            add(
                "min_overlap",
                20,
                TUTORIAL,
                "Guide discusses remaining overlap, not this mergePairs argument.",
                True,
                "source needed",
            )
            add("max_mismatch", 0, MERGE, "Exact overlap.")
        add(
            "error_model",
            "per-run",
            MANUAL + " " + BIGDATA,
            "Use binned learning per mate when available for binned scores.",
        )
        for mode in ["independent", "pseudo", "pooled"]:
            add(
                "pool",
                mode,
                TUTORIAL,
                "Pooled samples use pooled chimera removal. Otherwise consensus.",
            )
        add(
            "chimera",
            "by_pool",
            TUTORIAL + " " + MANUAL,
            "Consensus for independent and pseudo, pooled for pooled.",
        )
        add(
            "min_fold",
            "default",
            CONSENSUS + " " + POOLED,
            "1.5 for consensus and 2 for pooled.",
        )
        add("min_fold", 1, FOLD1, "Alternative parent abundance ratio.")
        add("min_fold", 4, FOLD4, "Upper limit discussed by the developer.")
    elif w in ("UNOISE", "OTU"):
        for value, url in [("1", MERGE30), ("0.5", VPIPE), ("0.01/base", EASY)]:
            add("max_ee", value, url, "Expected errors for centroid discovery.")
        if w == "UNOISE":
            for value, url in [(8, VSEARCH), (4, AU), (10, EASY)]:
                add("minsize", value, url, "Pooled minimum for UNOISE.")
            add("alpha", 2, VSEARCH, "Default abundance skew.")
            add("assignment_identity", "0.97", MAP, "Recruit reads at 97% identity.")
        else:
            add("minsize", 2, VSEARCH, "Exclude singletons from discovery.")
            add("minsize", 8, VSEARCH, "Higher OTU minimum.", True, "source needed")
            add("identity", "0.97", MERGE30, "Cluster and recruit at 97%.")
            add("identity", "0.99", OTU99, "Cluster and recruit at 99%.")
        add("assignment_search", "best", VSEARCH, "Exhaustive best hit.")
        add(
            "mapping_input",
            "merged" if paired else "raw",
            MERGE30,
            "Recruit before quality filtering.",
        )
        add("mapping_input", "filtered", EASY, "Recruit only filtered reads.")
        if w == "UNOISE":
            add(
                "assignment_identity",
                "1",
                MAP,
                "Recruit all merged reads at 100%.",
                True,
                "source needed",
            )
    elif w == "Swarm":
        add("distance", 1, SWARM, "Single difference.")
        add("seed_error", "0.0002", SWARM, "Maximum expected error per base.")
        add("fastidious", "on", SWARM, "Graft small clusters.")
        add("fastidious", "off", FASTIDIOUS, "Tool default.")
        add("support", "3-or-2", SWARM, "Three reads or two samples.")
        add(
            "support",
            "all",
            "",
            "Keep all clusters passing seed quality.",
            status="PROBE rule",
        )
    elif w == "mothur":
        add("maxambig", 0, SOP, "Exclude ambiguous bases.")
        add("maxhomop", 8, SOP, "Maximum homopolymer length.")
        add("maxhomop", 12, AU, "Maximum homopolymer length.")
        add(
            "window",
            "mothur.tsv",
            SOP,
            "Study alignment start, end and maximum length.",
        )
        window = folder / "mothur.tsv"
        spec = next(tables.rows(window), {}) if window.is_file() else {}
        length = int(spec.get("amplicon_length") or opts["amplicon_length"])
        diffs = max(1, length // 100)
        add(
            "diffs",
            diffs,
            SOP,
            "One difference per 100 bases. PROBE rule: round down, minimum one.",
        )
        for n in (diffs - 1, diffs + 1):
            if n >= 0:
                add(
                    "diffs",
                    n,
                    SOP,
                    "Adjacent pre-cluster threshold.",
                    True,
                    "source needed",
                )
        add("dereplicate", "t", SOP, "Remove within samples.")
        add("dereplicate", "f", DEREP, "Tool default.")
        add("cutoff", "0.03", SOP, "OptiClust distance.")
        add("cutoff", "0.01", SOP, "Finer OptiClust distance.", True, "source needed")
    elif w == "Deblur":
        add("input", "merged", JOIN, "VSEARCH merged pairs.")
        add("quality", "q-score", JOIN, "QIIME 2 quality-filter defaults.")
        add(
            "trim_length",
            "90%",
            "",
            "Longest length reached by at least 90% of merged reads.",
            status="PROBE rule",
        )
        add("trim_length", "90%-10", MINIMUM, "Ten bases shorter.", True)
        add("min_reads", 10, MINIMUM, "Minimum across samples.")
        add("min_reads", 1, MINIMUM, "Relax the study minimum.", True)
        add("min_size", 2, MINIMUM, "Minimum per sample.")
        add("chimera", "built-in", MINIMUM, "Deblur internal screen.")
        if opts.get("deblur_forward"):
            add("input", "forward", MINIMUM, "Separate forward-only comparison.", True)
            rows[-1]["tier"] = "comparison"
    if w in ("UNOISE", "OTU", "Swarm"):
        de_novo = "uchime3_denovo" if w == "UNOISE" else "uchime_denovo"
        has_ref = (folder / "chimera.fa").is_file()
        add(
            "chimera",
            de_novo,
            VSEARCH,
            "De novo screen."
            if has_ref
            else "not varied: no chimera reference supplied",
        )
        if has_ref:
            add(
                "chimera",
                de_novo + "+uchime_ref",
                VPIPE,
                "Additional reference screen with chimera.fa.",
            )
    if any((folder / n).is_file() for n in ("taxonomy.tsv", "genus.fa", "genus.fa.gz")):
        add(
            "non_target",
            "organelles",
            ORGANELLES,
            "Remove chloroplasts and mitochondria.",
        )
        add("non_target", "keep", ORGANELLES, "Unfiltered comparison.")
        add(
            "non_target",
            "extended",
            SOIL,
            "Remove organelles, eukaryotes and unassigned sequences. Preserve Archaea unless requested.",
        )
    if (folder / "negatives.tsv").is_file():
        for value in ("0.1", "0.5"):
            add(
                "decontam", value, DECONTAM, "Prevalence using named negative controls."
            )
    if opts.get("index_design"):
        add("uncross2", "off", UNCROSS, "Uncorrected comparison.")
        add(
            "uncross2",
            INDEX[opts["index_design"]],
            UNCROSS,
            "Run separately per sequencing run.",
        )
    add("lulu", "off", LULU, "Uncurated comparison.")
    add("lulu", "defaults", LULU, "Default post-clustering curation.")
    rows[-1]["tier"] = "comparison"
    return rows


def levels_for(w, folder, opts, paired, cuts):
    levels = catalog(w, folder, opts, paired, cuts)
    file = folder / "workflows.tsv"
    if file.exists():
        approved = {(r["setting"], r["value"]): r for r in levels}
        chosen = {}
        for r in tables.rows(
            file, ("workflow", "setting", "value", "source", "reason")
        ):
            if r["workflow"] != w:
                continue
            key = r["setting"], r["value"]
            if not r["source"].strip() or not r["reason"].strip():
                raise ValueError(f"Missing source or reason for {w} / {key}")
            if (
                key[0] == "chimera"
                and key[1].endswith("+uchime_ref")
                and not (folder / "chimera.fa").is_file()
            ):
                continue
            if key not in approved or r.get("tier", "main") != approved[key]["tier"]:
                raise ValueError(f"Unsupported value or tier for {w} / {key}")
            if key in chosen:
                raise ValueError(f"Duplicate {w} level {key}")
            chosen[key] = r
        narrowed = {
            k for (k, v), r in chosen.items() if r.get("tier", "main") == "main"
        }
        levels = [
            r
            for r in levels
            if r["tier"] != "main"
            or r["setting"] not in narrowed
            or (r["setting"], r["value"]) in chosen
        ]
    menu = {}
    extras = []
    for r in levels:
        k, v = r["setting"], r["value"]
        if r["tier"] != "main":
            if r["tier"] == "comparison" or opts.get("include_candidates"):
                extras.append((k, v))
        elif not opts.get("baseline_only") or k not in menu:
            menu.setdefault(k, []).append(v)
    if opts.get("baseline_only"):
        levels = [
            r
            for r in levels
            if r["tier"] == "main" and r["value"] == menu[r["setting"]][0]
        ]
        extras = []
    return levels, menu, extras
