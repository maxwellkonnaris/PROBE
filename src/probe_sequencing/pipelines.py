import hashlib
import json
import platform
import sys
from importlib.resources import files
from pathlib import Path

from . import __version__, automation, reads, reports


def read_json(path, limit=2**20):
    with Path(path).open("rb") as stream:
        raw = stream.read(limit + 1)
    if len(raw) > limit:
        raise ValueError(f"JSON exceeds {limit} bytes")
    try:
        obj = json.loads(
            raw.decode("utf-8-sig"), object_pairs_hook=automation.unique_fields
        )
        json.dumps(obj, allow_nan=False)
    except (RecursionError, UnicodeError, json.JSONDecodeError) as exc:
        raise ValueError("Expected JSON encoded as UTF-8") from exc
    return obj


def identity(spec):
    package = files("probe_sequencing")
    if getattr(sys, "frozen", False):
        code = reads.fingerprint(sys.executable)
    else:
        h = hashlib.sha256()
        for f in sorted(package.iterdir(), key=lambda item: item.name):
            if f.name.endswith((".py", ".R", ".html", ".json")) and f.is_file():
                h.update(
                    f.name.encode() + b"\0" + hashlib.sha256(f.read_bytes()).digest()
                )
        code = h.hexdigest()
    result = dict(
        probe=__version__,
        code_sha256=code,
        python=platform.python_version(),
        system=platform.system(),
        machine=platform.machine(),
    )
    return result


def inventory(paths):
    records = {}
    for name, path in sorted(paths.items()):
        if not path.exists() or path.is_symlink():
            raise ValueError(f"Missing or linked input {name}")
        for f in sorted(path.rglob("*")) if path.is_dir() else [path]:
            if (
                f.is_symlink()
                or (not f.is_dir() and not f.is_file())
                or not f.resolve().is_relative_to(path.resolve())
            ):
                raise ValueError(
                    "Pipeline inputs and results must be ordinary, unlinked files"
                )
            if f.is_dir():
                continue
            if f.stat().st_nlink > 1:
                raise ValueError("Hard-linked files are unsupported")
            key = name + "/" + f.relative_to(path).as_posix() if f != path else name
            records[key] = reads.fingerprint(f)
    return records


def check_products(root):
    lock = read_json(root / "run.lock.json", 64 * 1024 * 1024)
    if isinstance(lock, dict) and lock.get("recipe") == "sensitivity":
        products = {
            p.name: reads.fingerprint(p)
            for p in root.glob("*.tsv")
            if not p.is_symlink()
        }
        if (
            not products
            or products != lock.get("products")
            or "design.tsv" not in products
            or lock.get("schema_version") != 1
            or not isinstance(lock.get("options"), dict)
        ):
            raise ValueError("Invalid sensitivity lock or changed tables")
        return lock
    raise ValueError("Choose a PROBE sensitivity report for replay.")


def replay(directory, output, inputs=None):
    reports.verify(directory)
    if (
        not (directory / "run.lock.json").is_file()
        or (directory / "run.lock.json").is_symlink()
    ):
        raise ValueError("Choose a verified pipeline directory")
    lock = check_products(directory)
    from .cli import parser
    from .sensitivity import sensitivity

    automation.prepare(
        parser(),
        dict(
            command="sensitivity",
            arguments={
                **{k: v for k, v in lock["options"].items() if v is not None},
                "output": str(output),
            },
        ),
    )
    if not set(lock["options"]) <= set(
        automation.catalog(parser(), "sensitivity")["tools"][0]["inputSchema"][
            "properties"
        ]
    ) - {"inputs", "output"}:
        raise ValueError("Unexpected replay settings")
    if inputs is None and lock["inputs"]:
        if "inputs/PROBE-demo-v1.txt" in lock["inputs"]:
            from .example import demo

            return demo(output, expected=lock)
        raise ValueError("Supply the original input directory via --inputs.")
    genus_map = (
        directory / "genus_map.tsv" if "genus_map.tsv" in lock["products"] else None
    )
    return sensitivity(
        output,
        inputs=inputs,
        expected=lock,
        verified_genus=genus_map,
        verified_taxonomy=directory / "taxonomy_assignments.tsv"
        if "taxonomy_assignments.tsv" in lock["products"] else None,
        **lock["options"],
    )
