"""Small deterministic count experiment for offline use. No external software runs."""

import json
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from . import tables
from .sensitivity import sensitivity


def simulated_taxonomy():
    """Illustrate a split, a rename and incomplete coverage without a classifier."""
    result = {}
    for db, genera in [
        ("Example A", ["Alpha", "Alpha", "Beta", "Gamma"]),
        ("Example B", ["Alpha", "Delta", "Epsilon", "Gamma"]),
    ]:
        result[db] = {}
        for feature, genus in zip(
            ("Oak", "Pine", "Maple", "Birch"), genera, strict=True
        ):
            family = "F1" if feature in ("Oak", "Pine") else "F2"
            score = 95
            if db == "Example B":
                score = {"Pine": 70, "Birch": 35}.get(feature, 95)
            result[db][feature] = (
                ["Domain 1", "Phylum 1", "Class 1", "Order 1", family, genus],
                [100] * 5 + [score],
            )
    return result


def demo(output, expected=None):
    design, counts = [], []
    for workflow, setting in (("A", "filter"), ("B", "threshold")):
        for level, pool in product((1, 2), ("local", "pooled")):
            config = {setting: [workflow, level], "pool": [workflow, pool]}
            for role in ("choice", "half1", "half2"):
                run = f"{workflow}-{level}-{pool}-{role}"
                design.append(
                    dict(
                        dataset="Synthetic",
                        workflow=workflow,
                        run=run,
                        configuration=json.dumps(config),
                        role=role,
                        reason="Simulated counts for the PROBE tour",
                    )
                )
                for i in range(6):
                    profile = {
                        "Oak": 120 + 4 * i,
                        "Pine": (80 if workflow == "A" else 60) + 2 * i,
                        "Maple": (44 if level == 1 else (0 if workflow == "A" else 32))
                        + 2 * (i % 2),
                        "Birch": 18 if pool == "pooled" else 2 * i,
                    }
                    for j, (feature, n) in enumerate(profile.items()):
                        offset = min(n // 2, (i + j) % 3)
                        value = {
                            "choice": n,
                            "half1": n // 2 + offset,
                            "half2": n // 2 - offset,
                        }[role]
                        counts.append(
                            dict(
                                run=run,
                                sample=f"Sample-{i + 1}",
                                feature=feature,
                                count=value,
                            )
                        )
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder / "PROBE-demo-v1.txt").write_bytes(b"Synthetic workflow example v1")
        tables.write_rows(folder / "design.tsv", design)
        tables.write_rows(folder / "counts.tsv", counts)
        return sensitivity(
            output, folder, expected=expected, demo_taxonomy=simulated_taxonomy()
        )
