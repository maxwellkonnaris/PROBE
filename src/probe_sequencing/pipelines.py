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


def check_products(root, verified=None):
    """Reuse digests verified in the same pass, including legacy lock-only tables."""
    verified = verified or {}
    lock = read_json(root / "run.lock.json", 64 * 1024 * 1024)
    if not isinstance(lock, dict) or lock.get("recipe") != "sensitivity":
        raise ValueError("Choose a PROBE sensitivity report for replay.")
    products = {
        p.name: verified.get(p.name) or reads.fingerprint(p)
        for p in root.glob("*.tsv")
        if not p.is_symlink()
    }
    if (
        products != lock.get("products")
        or "design.tsv" not in products
        or lock.get("schema_version") != 1
        or not all(
            isinstance(lock.get(k), dict) for k in ("options", "inputs", "environment")
        )
    ):
        raise ValueError("Invalid sensitivity lock or changed tables")
    return lock


def replay(directory, output, inputs=None):
    from .cli import parser
    from .sensitivity import sensitivity

    directory = Path(directory)
    lock = reports.verified_lock(directory)
    spec = automation.catalog(parser(), "sensitivity")["tools"][0]["inputSchema"]
    fields = spec["properties"]
    for key, value in lock["options"].items():
        if key not in fields or key in {"inputs", "output"}:
            raise ValueError("Unexpected replay settings")
        if value is not None:
            automation.validate(value, fields[key], key)
    automation.validate(str(output), fields["output"], "output")
    if inputs is None and lock["inputs"]:
        if "inputs/PROBE-demo-v1.txt" in lock["inputs"]:
            from .example import demo

            return demo(output, expected=lock)
        raise ValueError("Supply the original input directory via --inputs.")

    def saved(name):
        return directory / name if name in lock["products"] else None

    return sensitivity(
        output,
        inputs=inputs,
        expected=lock,
        verified_genus=saved("genus_map.tsv"),
        verified_taxonomy=saved("taxonomy_assignments.tsv"),
        **lock["options"],
    )
