"""Streaming delimited tables with explicit, non-overwriting output."""

import bz2
import csv
import gzip
import os
import tempfile
from contextlib import contextmanager
from pathlib import Path


@contextmanager
def output(path, *, binary=False):
    target = Path(path)
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"{target} exists. Choose a new output path.")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as directory:
        temp = Path(directory) / "result"
        with temp.open("wb") if binary else open_text(temp, "wt", target) as fh:
            yield fh
        # Atomic publication without replacing a competing writer's output.
        os.link(temp, target)


def open_text(path, mode="rt", format_path=None):
    suffix = Path(format_path or path).suffix.lower()
    opener = {".gz": gzip.open, ".bz2": bz2.open}.get(suffix, open)
    return opener(path, mode, encoding="utf-8-sig" if "r" in mode else "utf-8", newline="")


def delimiter(path):
    if Path(path).suffix.lower() in (".gz", ".bz2"):
        path = Path(path).with_suffix("")
    return "\t" if Path(path).suffix.lower() in {".tsv", ".tab", ".txt"} else ","


def rows(path, required=()):
    with open_text(path) as f:
        header = f.readline()
        if header.startswith("version https://git-lfs.github.com/spec/"):
            raise ValueError(f"{path} is a Git LFS pointer. Download the data before reading it.")
        f.seek(0)
        reader = csv.DictReader(f, delimiter="\t" if "\t" in header else ",", strict=True)
        cols = [name.strip() for name in reader.fieldnames or []]
        if not cols or not all(cols) or len(set(cols)) != len(cols):
            raise ValueError(f"{path}: empty or duplicate column names")
        reader.fieldnames = cols
        missing = set(required) - set(cols)
        if missing:
            raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{reader.line_num}: wrong number of fields")
            yield row


def write_rows(path, records):
    count = 0
    with output(path) as fh:
        for row in records:
            if not count:
                writer = csv.DictWriter(
                    fh, fieldnames=list(row), delimiter=delimiter(path), lineterminator="\n"
                )
                writer.writeheader()
            if len(row) != len(writer.fieldnames):
                raise ValueError(f"Output fields changed at record {count + 1}")
            writer.writerow(row)
            count += 1
        if not count:
            raise ValueError("No records found. Check the input and filters.")
    return count
