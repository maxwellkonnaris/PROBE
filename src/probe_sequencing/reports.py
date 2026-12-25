"""Portable reports. A manifest authenticates neither authorship nor input provenance."""

import json
import platform
from datetime import datetime, timezone
from importlib.resources import files
from itertools import islice
from pathlib import Path

from . import __version__, reads, tables


def studio(destination, data=None, plot=None):
    kind = data["kind"]
    page = (
        kind + ".html" if kind in ("benchmark", "sensitivity", "joint") else "plan.html"
    )
    template = files("probe_sequencing").joinpath(page).read_text(encoding="utf8")
    if kind == "joint":
        template = template.replace(
            "/*EFFECTS*/",
            "\n".join(
                files("probe_sequencing").joinpath(script).read_text("utf8")
                for script in ("matrix.js", "effects.js")
            ),
        )
    data = dict(data, plot=plot)
    payload = (
        json.dumps(data, allow_nan=False, ensure_ascii=True)
        .replace("<", r"\u003c")
        .replace(">", r"\u003e")
        .replace("&", r"\u0026")
    )
    with tables.output(destination) as stream:
        stream.write(template.replace("/*REPORT*/null", payload))
    return {"output": str(destination)}


def save(
    root, kind, title, summary, sections, notes, options=None, *, previews=(), plot=None
):
    payload = {
        "schema_version": 1,
        "kind": kind,
        "title": title,
        "summary": summary,
        "notes": notes,
        "sections": [],
        "version": __version__,
        "created": datetime.now(timezone.utc).isoformat(),
        "settings": options or {},
        "python": platform.python_version(),
    }
    for name, records in sections.items():
        filename = name + ".tsv"
        if not records:
            continue
        n = tables.write_rows(root / filename, records)
        preview = []
        with_rows = tables.rows(root / filename)
        limit = 500
        paired = kind == "benchmark" and name in ("pairs", "tests", "effects")
        if paired:
            limit = 5000
        for item in islice(with_rows, limit):
            if len(preview) * min(80, len(item)) >= (80000 if paired else 12000):
                break
            if name in ("annotations", "runs"):
                item = {k: v for k, v in item.items() if "contact" not in k.lower()}
            preview.append(dict(islice(item.items(), 80)))
            column_count = len(item)
        with_rows.close()
        payload["sections"].append(
            dict(name=name, rows=preview, total=n, columns=column_count)
        )
    payload["sections"].extend(previews)
    with tables.output(root / "report.json") as f:
        json.dump(payload, f, ensure_ascii=False, allow_nan=False, indent=2)
    studio(root / "report.html", payload, plot)
    digests = {
        p.name: reads.fingerprint(p)
        for p in sorted(root.iterdir())
        if p.name != "INCOMPLETE" and p.is_file()
    }
    with tables.output(root / "checksums.json") as f:
        json.dump(digests, f, indent=2)
    return {
        "directory": str(root),
        "report": str(root / "report.html"),
        "summary": summary,
    }


def verify(directory):
    root = Path(directory)
    if (root / "INCOMPLETE").exists() or not (root / "COMPLETE").is_file():
        raise ValueError("This run is incomplete. Use a completed report folder.")
    manifest = root / "checksums.json"
    if manifest.is_symlink():
        raise ValueError("Unexpected checksum link")
    data = json.loads(manifest.read_text(encoding="utf8"))
    if not isinstance(data, dict) or not {"report.html", "report.json"} <= data.keys():
        raise ValueError("Invalid report manifest")
    bad = []
    for name, digest in data.items():
        if (
            not name
            or "/" in name
            or "\\" in name
            or ":" in name
            or name in (".", "..")
        ):
            raise ValueError("Expected flat report filenames")
        p = root / name
        if p.is_symlink() or not p.is_file() or reads.fingerprint(p) != digest:
            bad.append(name)
    if bad:
        raise ValueError(f"Missing or changed: {', '.join(bad)}")
    count = len(data)
    if "run.lock.json" in data:
        from .pipelines import check_products

        lock = check_products(root)
        count += len(set(lock["products"]) - data.keys())
    return {"verified": count, "directory": str(root)}
