"""Content-addressed intermediates scoped to one fresh workflow output."""

import hashlib
import json
import shutil
from collections import Counter
from contextvars import ContextVar
from pathlib import Path

from . import reads, tables

active = ContextVar("workflow_stages", default=None)


def digest(data):
    return hashlib.sha256(
        json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


class Store:
    def __init__(self, root, folder, opts):
        self.root = root / "stages"
        self.root.mkdir()
        self.files = {}
        self.records = {}
        self.inputs = {
            name: reads.fingerprint(folder / name)
            for name in (
                "negatives.tsv",
                "taxonomy.tsv",
                "genus.fa",
                "genus.fa.gz",
                "chimera.fa",
                "alignment.fasta.gz",
                "mothur.tsv",
                "sequencing_runs.tsv",
                "primers.tsv",
            )
            if (folder / name).is_file()
        }
        self.context = digest(
            [self.inputs, opts["seed"], opts["threads"], opts.get("remove_archaea")]
        )

    def fingerprint(self, path):
        p = Path(path)
        st = p.stat()
        key = (p, st.st_ino, st.st_size, st.st_mtime_ns)
        if key not in self.files:
            self.files[key] = reads.fingerprint(p)
        return self.files[key]

    def libraries(self, libs):
        return [
            (
                r["Accession"],
                r["batch"],
                r.get("bins"),
                self.fingerprint(r["Fastq1"]),
                self.fingerprint(r["Fastq2"]) if r["Fastq2"] else "",
            )
            for r in libs
        ]

    def stage(self, name, inputs, settings):
        source = digest([self.context, inputs])
        params = digest(settings)
        key = digest([name, source, params])
        if key in self.records:
            self.records[key]["reused"] += 1
        else:
            self.records[key] = dict(
                stage=name,
                sha256=key,
                inputs_sha256=source,
                settings_sha256=params,
                reused=0,
            )
        return self.root / key

    def save(self):
        if self.records:
            tables.write_rows(self.root.parent / "stages.tsv", self.records.values())

    def command(self, args, cwd, execute):
        outputs = {
            "--fastqout",
            "--nonchimeras",
            "--centroids",
            "--uc",
            "--userout",
            "--output",
            "-o",
            "-w",
            "--output-path",
        }
        params, inputs, targets = [], [], []
        for i, value in enumerate(args):
            path = cwd / value
            if i and (args[i - 1] in outputs or args[i - 1].startswith("--o-")):
                targets.append(path)
                params.append("<output>")
            elif i and path.is_file():
                if value == "manifest.tsv" and args[0] == "qiime":
                    inputs.append(
                        [
                            (r["sample-id"], self.fingerprint(r["absolute-filepath"]))
                            for r in tables.rows(path)
                        ]
                    )
                else:
                    inputs.append(self.fingerprint(path))
                params.append("<input>")
            else:
                params.append(value)
        if not targets or not inputs:
            return execute()
        cache = self.stage(" ".join(args[:2]), inputs, params)
        if cache.is_dir():
            for i, target in enumerate(targets):
                stored = cache / str(i)
                if stored.is_dir():
                    shutil.copytree(stored, target)
                else:
                    shutil.copyfile(stored, target)
            return
        execute()
        cache.mkdir()
        for i, target in enumerate(targets):
            if target.is_dir():
                shutil.copytree(target, cache / str(i))
            else:
                shutil.copyfile(target, cache / str(i))


def clean(step, value, counts, process):
    store = active.get()
    if store is None:
        return process(counts)
    path = store.stage(step, counts, value).with_suffix(".json")
    if path.exists():
        return {s: Counter(c) for s, c in json.loads(path.read_text()).items()}
    result = process(counts)
    path.write_text(json.dumps(result))
    return result
