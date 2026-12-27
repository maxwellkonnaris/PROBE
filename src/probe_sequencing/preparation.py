"""Common input preparation for every native workflow."""

import re
import shutil
import subprocess

from . import reads, tables
from .workflows import invoke


def tool_version(name):
    executable = shutil.which(name)
    if not executable:
        raise ValueError(f"Install {name} in the active environment")
    result = subprocess.run([executable, "--version"], capture_output=True, text=True)
    if result.returncode:
        raise ValueError(f"Could not identify {name}")
    return (result.stdout or result.stderr).strip().splitlines()[0]


def trim(folder, tmp, threads, mode="discard:0.1"):
    tool_version("cutadapt")
    primers = [
        r["primer"].strip().upper()
        for r in tables.rows(folder / "primers.tsv", ["primer"])
    ]
    libs = list(reads.inventory(folder))
    if not primers or any(not re.fullmatch("[ACGTRYSWKMBDHVN]+", p) for p in primers):
        raise ValueError("Use one IUPAC primer per mate in primers.tsv")
    for i, lib in enumerate(libs):
        paths = [lib[k] for k in ("Fastq1", "Fastq2") if lib[k]]
        if len(paths) != len(primers):
            raise ValueError("Use one observed primer per mate, in mate order")
        lib["raw_fragments"] = sum(
            1 for _ in reads.paired_records(paths[0], lib["Fastq2"] or None)
        )
        args = [
            "cutadapt",
            *(["--discard-untrimmed"] if mode.startswith("discard") else []),
            "--error-rate",
            mode.split(":")[1],
            "--minimum-length",
            1,
            "--cores",
            threads,
        ]
        for j, primer in enumerate(primers):
            adapter = "^" + primer
            if len(primers) == 2:
                opposite = primers[1 - j].translate(
                    str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
                )[::-1]
                adapter += "..." + opposite + ";optional"
            dest = tmp / f"{i}-{j}.fq"
            args.extend(["-G" if j else "-g", adapter, "-p" if j else "-o", dest])
            lib["Fastq" + str(j + 1)] = str(dest)
        invoke([*args, *paths], tmp)
        if not (tmp / f"{i}-0.fq").stat().st_size:
            raise ValueError(
                f"Primer trimming removed all reads for {lib['Accession']}"
            )
    return libs
