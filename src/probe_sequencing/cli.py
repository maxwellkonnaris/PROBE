"""Command line and typed JSON entry points for PROBE."""

import argparse
import csv
import json
import sys
import zlib
from pathlib import Path

from . import __version__, automation, pipelines, reports


def positive(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return n


def out(c):
    c.add_argument(
        "-o",
        "--output",
        required=True,
        type=Path,
        help="New output file or directory. Existing results are preserved.",
    )


def register(cmd):
    """Share the same argument definitions with the optional Biowzrd integration."""

    def joint_options(c):
        c.add_argument(
            "--joint",
            action="store_true",
            help="Compare combinations together and allocate total variation",
        )
        c.add_argument(
            "--max-pipelines",
            type=positive,
            default=360,
            help="Maximum number of balanced estimation pipelines, excluding controls and extra matches",
        )
        c.add_argument(
            "--matched-runs",
            type=int,
            default=20,
            help="Up to this many extra one-step comparison runs per sampled grid (0 disables)",
        )

    def threads(c):
        c.add_argument(
            "-t",
            "--threads",
            type=positive,
            default=1,
            help="Worker threads, also the maximum concurrent R sessions for random splits (default: 1)",
        )

    c = cmd(
        "design",
        "Review an assay guide or build a matched design from a choices table.",
        "--assay bulk -o study-plan",
    )
    c.add_argument(
        "--assay",
        choices=["amplicon", "shotgun", "bulk", "singlecell", "post"],
        default="amplicon",
    )
    joint_options(c)
    c.add_argument(
        "--choices",
        type=Path,
        help="Optional table with id, step, tool, setting, reason and optional excludes",
    )
    c.add_argument("--dataset", default="Study")
    c.add_argument(
        "--ampliseq",
        nargs="+",
        type=Path,
        help="nf-core samplesheet, optionally followed by two matching half sheets",
    )
    c.add_argument(
        "--split-reads",
        action="store_true",
        help="Write balanced complementary FASTQ halves for one local ampliseq sheet",
    )
    c.add_argument(
        "--primers", nargs="+", help="Forward and reverse primers for ampliseq"
    )
    c.add_argument(
        "--already-trimmed",
        action="store_true",
        help="Confirm input to ampliseq has primers removed",
    )
    c.add_argument(
        "--profile",
        choices=["docker", "singularity", "apptainer", "conda"],
        default="docker",
    )
    c.add_argument("--backgrounds", type=positive, default=10)
    c.add_argument("--seed", type=positive, default=42)
    out(c)
    c = cmd(
        "sensitivity",
        "Separate variation across tools from variation within tools. Supply an amplicon FASTQ folder, sparse run tables, or the synthetic pilot.",
        "--demo -o step-review",
    )
    joint_options(c)
    c.set_defaults(max_pipelines=None)
    c.add_argument(
        "--workflows",
        action="store_true",
        help="Compare all six workflows. Use --only to restrict the selection.",
    )
    c.add_argument(
        "--only",
        nargs="+",
        metavar="NAME",
        help="Run only these FASTQ workflows (DADA2, UNOISE, OTU, Swarm, mothur, Deblur).",
    )
    c.add_argument(
        "--block-name",
        metavar="NAME",
        help="Singular name for a sampling unit in the report, e.g. well, site or patient.",
    )
    c.add_argument(
        "--dataset-name",
        help="Name this FASTQ study. Match the dataset column in study metadata.",
    )
    c.add_argument(
        "--swarm",
        action="store_true",
        help="Include Swarm v3 with VSEARCH merging and chimera checks.",
    )
    c.add_argument(
        "--mothur",
        action="store_true",
        help="Include the mothur MiSeq workflow with study-supplied references.",
    )
    c.add_argument(
        "--deblur",
        action="store_true",
        help="Include merged-pair QIIME 2 Deblur (already included by default).",
    )
    c.add_argument(
        "--include-candidates",
        action="store_true",
        help="Run candidates separately from the main comparisons.",
    )
    c.add_argument("--index-design", choices=["unique-dual", "combinatorial", "single"])
    c.add_argument(
        "--length-range",
        metavar="MIN:MAX",
        help="Compare an inclusive merged length window with no extra screen.",
    )
    c.add_argument(
        "--remove-archaea",
        action="store_true",
        help="Explicitly exclude Archaea using a taxonomy reference.",
    )
    c.add_argument(
        "--deblur-forward",
        action="store_true",
        help="Also run a separate forward-only Deblur comparison.",
    )
    c.add_argument(
        "--baseline-only",
        action="store_true",
        help="Run the first declared configuration of each selected workflow without perturbations or split controls.",
    )
    c.add_argument(
        "--amplicon-length",
        type=positive,
        help="Longest expected primer-free insert in bases. Required for paired workflows.",
    )
    c.add_argument(
        "--plan-only",
        action="store_true",
        help="Inspect planned comparisons, requirements and quality profiles before running workflows.",
    )
    c.add_argument(
        "--keep-stages",
        action="store_true",
        help="Keep hashed intermediate files after a successful workflow run.",
    )
    c.add_argument(
        "--no-workflow-splits",
        action="store_true",
        help="Omit complementary half runs to reduce workflow runtime. No noise estimate will be reported.",
    )
    c.add_argument(
        "--null-splits",
        type=positive,
        help="Check random partitions with ALDEx3 (suggest 100). Use --inputs with a finished report to reuse counts.",
    )
    c.add_argument(
        "--null-group",
        help="Use only this group for random splits. Required with groups.tsv.",
    )
    c.add_argument(
        "--finding-draws",
        type=positive,
        help="Optional biological bootstrap refits of joint ALDEx3 shares, at least 20",
    )
    c.add_argument(
        "--inputs",
        type=Path,
        help="Folder of paired or single amplicon reads, or design.tsv and counts.tsv",
    )
    c.add_argument(
        "--demo",
        action="store_true",
        help="Generate two synthetic communities with known sample profiles",
    )
    c.add_argument(
        "--assay",
        choices=["amplicon", "shotgun", "bulk", "singlecell", "post"],
        default="amplicon",
    )
    c.add_argument(
        "--backgrounds",
        type=positive,
        default=10,
        help="Frozen configurations for raw data",
    )
    c.add_argument(
        "--steps",
        nargs="+",
        help="Steps to compare, e.g. trimming filtering read_use minimum_count, denoising with external tools, or database with multiple references",
    )
    c.add_argument(
        "--reads-per-sample",
        type=positive,
        help="Pilot only. Seeded sample of up to this many fragments per FASTQ library (default 5000). Put custom choices.tsv in the input folder.",
    )
    c.add_argument(
        "--max-mismatch-rate",
        type=float,
        default=0.1,
        help="Fraction of discordant bases allowed in a paired overlap (0 to 0.2)",
    )
    c.add_argument(
        "--export-run",
        help="Write the named run's final matrix as BIOM and R-ready TSV",
    )
    c.add_argument(
        "--case", help="Case group in groups.tsv for ALDEx3 across pipelines"
    )
    c.add_argument("--control", help="Reference group in groups.tsv")
    c.add_argument(
        "--da-draws",
        type=positive,
        default=128,
        help="Monte Carlo draws per ALDEx3 fit",
    )
    c.add_argument("--gamma", type=float, default=0.5, help="ALDEx3 scale uncertainty")
    c.add_argument(
        "--vsearch",
        action="store_true",
        help="Include installed VSEARCH UNOISE and OTU clustering",
    )
    c.add_argument(
        "--dada2", action="store_true", help="Include installed DADA2 via Rscript"
    )
    c.add_argument("--seed", type=positive, default=42)
    c.add_argument(
        "--draws", type=positive, default=500, help="Biological bootstrap resamples"
    )
    c.add_argument(
        "--container-digest", help="Optional user-supplied sha256 image digest"
    )
    c.add_argument(
        "--database-release", help="Optional user-supplied reference release"
    )
    threads(c)
    out(c)
    c = cmd(
        "benchmark",
        "Compare preprocessing choices on the same samples. Use count matrices, a FASTQ folder or the built-in example.",
        "--matrices original.tsv filtered.tsv -o sensitivity",
    )
    c.add_argument(
        "--matrices",
        type=Path,
        nargs="+",
        help="One count matrix per method, feature rows and sample columns. Add one path per line.",
    )
    c.add_argument(
        "--labels",
        nargs="+",
        help="Optional method names in matrix order, one per line",
    )
    c.add_argument(
        "--design",
        type=Path,
        help="Optional table with method and one column per processing choice",
    )
    c.add_argument(
        "--blocks",
        type=Path,
        help="Optional sample and block columns. Average differences within donor or block before testing.",
    )
    c.add_argument(
        "--shared",
        action="store_true",
        help="Use only shared IDs and report all exclusions",
    )
    c.add_argument(
        "--directory", type=Path, help="Folder of single-end or paired FASTQs"
    )
    c.add_argument(
        "--feature",
        choices=["gc", "length", "quality"],
        help="Group reads by GC percentage, length or mean Phred",
    )
    c.add_argument(
        "--trim",
        type=positive,
        help="Trim trailing bases below this Phred score (default 20)",
    )
    c.add_argument(
        "--min-mean",
        type=positive,
        help="Minimum mean read quality for filtering (default 25)",
    )
    c.add_argument(
        "--demo", action="store_true", help="Compare four choices on synthetic reads"
    )
    out(c)


def parser():
    p = automation.Parser(
        prog="probe",
        description="Measure how preprocessing changes sequencing counts and findings.",
        epilog="Start with probe demo -o review, probe workbench or probe schema.",
    )
    p.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    p.add_argument(
        "--json",
        action="store_true",
        help="Versioned JSON results and errors for automation",
    )
    sub = p.add_subparsers(required=True, dest="command", metavar="COMMAND")

    def cmd(name, desc, example=""):
        return sub.add_parser(
            name,
            help=desc,
            description=desc,
            epilog=("Example: probe " + name + " " + example) if example else None,
        )

    c = cmd(
        "demo", "Compare synthetic workflows on the same six samples.", "-o example"
    )
    out(c)
    register(cmd)
    c = cmd(
        "merge-order",
        "Compare merging before and after DADA2 denoising in a separate folder.",
        "comparison --inputs reads -o merge-check",
    )
    c.add_argument(
        "directory", type=Path, help="Verified paired DADA2 workflow results"
    )
    c.add_argument(
        "--inputs", type=Path, required=True, help="Original FASTQ input directory"
    )
    out(c)
    c = cmd(
        "swaps",
        "Trace workflow differences through four diagnostic steps.",
        "baselines --inputs reads -o swaps",
    )
    c.add_argument(
        "directory",
        type=Path,
        help="Verified normal workflow results with baseline runs",
    )
    c.add_argument(
        "--inputs", type=Path, required=True, help="Original FASTQ input directory"
    )
    c.add_argument(
        "--cache", type=Path, help="Reusable block directory (default: OUTPUT/cache)"
    )
    out(c)
    c = cmd(
        "summarize",
        "Compare setting shares across verified workflow reports.",
        "out1 out2 out3 -o summary",
    )
    c.add_argument(
        "directories", nargs="+", type=Path, help="Finished workflow report directories"
    )
    out(c)
    c = cmd(
        "replay",
        "Check a completed pipeline and repeat it in a fresh folder.",
        "first-run -o repeated",
    )
    c.add_argument("directory", type=Path, help="Original completed pipeline directory")
    c.add_argument(
        "--inputs", type=Path, help="Same input files, optionally in a new location"
    )
    out(c)
    c = cmd("workbench", "Open the complete local tool catalog in a browser.")
    c.add_argument("--workspace", type=Path, default=Path.cwd())
    c.add_argument("--no-browser", action="store_true")
    c.add_argument("--port", type=int, default=0)
    c = cmd(
        "verify", "Check completed report files against saved SHA-256 values.", "report"
    )
    c.add_argument("directory", type=Path)
    c = cmd("schema", "Print JSON tool definitions for automation.", "sensitivity")
    c.add_argument("tool", nargs="?")
    c = cmd(
        "request",
        "Read one JSON tool call or an array of calls. Defaults to stdin.",
        "jobs.json --plan",
    )
    c.add_argument("path", nargs="?", default="-")
    c.add_argument(
        "--plan",
        action="store_true",
        help="Validate argument types without running any tools",
    )
    c.add_argument(
        "--keep-going", action="store_true", help="Continue after runtime failures"
    )
    return p


def dispatch(args):
    from . import design, sensitivity
    from .example import demo

    if args.command == "merge-order":
        from .merge_order import compare

        return compare(args.directory, args.inputs, args.output)
    if args.command == "swaps":
        from .swaps import swaps

        return swaps(args.directory, args.inputs, args.output, args.cache)
    if args.command == "summarize":
        from .summary import summarize

        return summarize(args.directories, args.output)
    if args.command == "schema":
        return automation.catalog(parser(), args.tool)
    if args.command == "workbench":
        from .workbench import serve

        return serve(args.workspace, args.no_browser, args.port)
    if args.command == "benchmark":
        from .benchmark import benchmark

        handler = benchmark
    else:
        handler = {
            "design": design.plan,
            "sensitivity": sensitivity.sensitivity,
            "verify": reports.verify,
            "demo": demo,
            "replay": pipelines.replay,
        }[args.command]
    return handler(
        **{k: v for k, v in vars(args).items() if k not in ("command", "json")}
    )


def run_one(args):
    try:
        return 0, dispatch(args)
    except ImportError as exc:
        return 2, dict(code="missing_dependency", message=str(exc))
    except (
        OSError,
        ValueError,
        RuntimeError,
        EOFError,
        zlib.error,
        csv.Error,
        KeyError,
        OverflowError,
    ) as exc:
        return 1, dict(
            code="output_exists"
            if isinstance(exc, FileExistsError)
            else "invalid_data",
            message=str(exc),
        )


def envelope(command, status, data):
    return {
        "schema_version": 1,
        "version": __version__,
        "command": command,
        "ok": status == 0,
        "exit_code": status,
        ("result" if not status else "error"): data,
    }


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    structured = argv[:1] in (["--json"], ["request"])
    command = None
    root = parser()
    try:
        if argv[:1] == ["--json"] and any(
            x in ("--help", "-h", "--version") for x in argv
        ):
            spec = (
                automation.catalog(root)
                if "--version" not in argv
                else {"version": __version__}
            )
            print(json.dumps(envelope("schema", 0, spec)))
            return 0
        args = root.parse_args(argv)
        command = args.command
        if command == "request":
            jobs = automation.load_jobs(args.path, root, False)
            items = []
            status = 0
            for job in jobs:
                rc, data = (0, {"plan_only": True}) if args.plan else run_one(job)
                items.append(envelope(job.command, rc, data))
                status = max(status, rc)
                if rc and not args.keep_going:
                    break
            result = {"items": items, "skipped": len(jobs) - len(items)}
            if status:
                result.update(code="job_failed", message="One or more calls failed")
        else:
            status, result = run_one(args)
    except automation.UsageError as e:
        status, result = 2, dict(code="invalid_arguments", message=str(e))
    except (OSError, ValueError) as e:
        status, result = 1, dict(code="invalid_request", message=str(e))
    except KeyboardInterrupt:
        status, result = 130, dict(code="interrupted", message="Interrupted")
    if structured:
        print(json.dumps(envelope(command, status, result), allow_nan=False))
    elif not status:
        print(json.dumps(result, allow_nan=False))
    elif result["code"] == "missing_runs":
        print(json.dumps(result["details"]))
    else:
        print(f"probe {command or ''}: {result['message']}", file=sys.stderr)
        if command is None:
            print("Run probe --help for commands.", file=sys.stderr)
    return status


def entrypoint():
    if len(sys.argv) != 1:
        raise SystemExit(main())
    if getattr(sys, "frozen", False) or sys.argv[0].lower().endswith(".pyz"):
        app = Path(
            sys.executable if getattr(sys, "frozen", False) else sys.argv[0]
        ).resolve()
        folder = app.parent / "probe-workspace"
        try:
            if folder.is_symlink():
                raise ValueError("Choose a regular workspace directory")
            folder.mkdir(exist_ok=True)
        except (OSError, ValueError) as e:
            raise SystemExit(f"{e}. Move probe to a writable project folder.") from e
        raise SystemExit(main(["workbench", "--workspace", str(folder)]))
    raise SystemExit(main(["--help"]))
