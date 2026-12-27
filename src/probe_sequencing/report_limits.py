"""Bound only the offline preview. TSV files and study summaries stay complete."""

import json

LIMIT = 20_000_000


def size(value):
    raw = json.dumps(value, ensure_ascii=True, separators=(",", ":"))
    return len(raw) + 5 * sum(raw.count(c) for c in "<>&")


def trim_panel(panel, key, n):
    for field in ("features", "stats", key):
        del panel[field][n:]


def limit_uncertainty(data, limit):
    views = [view for datasets in data.values() for view in datasets.values()]
    while size(data) > limit:
        samples = [s for v in views for s in v["samples"].values()]
        largest = max((len(s["features"]) for s in samples), default=0)
        if largest > 1:
            for sample in samples:
                trim_panel(sample, "counts", largest // 2)
        elif any(len(v["samples"]) > 1 for v in views):
            for view in views:
                ids = list(view["samples"])
                for name in ids[max(1, len(ids) // 2) :]:
                    del view["samples"][name]
        else:
            effects = [v["effects"] for v in views if "effects" in v]
            largest = max((len(e["features"]) for e in effects), default=0)
            if largest <= 1:
                return False
            for effect in effects:
                trim_panel(effect, "estimates", largest // 2)
    return True


def sequence_size(datasets, limit):
    used = 2
    for d, data in datasets.items():
        used += size(d) + 2
        for key, value in data.items():
            used += size(key) + 2
            if key in ("samples", "comparisons"):
                used += 2
                for name, rows in value.items():
                    used += size(name) + size(rows) + 2
                    if used > limit:
                        return used
            else:
                used += size(value)
    return used


def apply(detail, limit=LIMIT):
    notes = []
    if not limit_uncertainty(detail.get("uncertainty", {}), limit):
        detail["uncertainty"] = {}
        notes.append(
            "Uncertainty preview exceeds the display limit. See the uncertainty TSV files."
        )
    presence = detail.get("presence", {})
    if size(presence) > limit:
        panels = [p for d in presence.values() for p in d.values()]
        for panel in panels:
            panel["total"] = len(panel["features"])
            panel["features"].sort(key=lambda row: -row[2])
        while size(presence) > limit:
            if not any(p["features"] for p in panels):
                notes.append(
                    "Presence preview exceeds the display limit. See feature_presence.tsv."
                )
                presence.clear()
                break
            for panel in panels:
                del panel["features"][len(panel["features"]) // 2 :]
    # Retain whole sample columns in both views. Omitting individual cells
    # would turn unshown values into false zeros in the matrix.
    sets = [detail.get(k, {}) for k in ("sequences", "merged_sequences")]
    if any(sequence_size(d, limit) > limit for d in sets):
        from .reports import display_values

        for datasets in sets:
            for data in datasets.values():
                for field in ("average", "diversity"):
                    if field in data:
                        data[field] = display_values(data[field])
                div = data.get("diversity", {})
                if div.get("distances") and size(div["distances"]) > limit // 2:
                    div["distances"] = []
                    notes.append(
                        "Individual sample-pair distances omitted for size. Agreement uses all pairs."
                    )
    while any(sequence_size(d, limit) > limit for d in sets):
        if not any(len(data["samples"]) > 1 for d in sets for data in d.values()):
            for d in sets:
                d.clear()
            notes.append(
                "Sequence preview exceeds the display limit. See cell_variability.tsv and its merged version."
            )
            break
        for datasets in sets:
            for data in datasets.values():
                ids = data.setdefault("sampleIds", list(data["samples"]))
                keep = max(1, len(data["samples"]) // 2)
                if keep <= 5 and len(data["samples"]) > 5:
                    for s in ids[:keep]:
                        data["samples"][s] = display_values(data["samples"][s])
                for s in ids[keep:]:
                    data["samples"].pop(s, None)
                    data.get("comparisons", {}).pop(s, None)
    detail["previewNotes"] = list(dict.fromkeys(notes))


def pipeline_names(views, design, options):
    from .presence import standard

    defaults = {}
    for row in design:
        if row["role"] in ("choice", "matched") and standard(row):
            config = options.get(row["run"]) or json.loads(
                row.get("configuration") or "{}"
            )
            defaults[row["dataset"], row["workflow"]] = config

    def level(key, method, value, show_method):
        text = str(value).replace("_", " ")
        if (
            key in ("identity", "assignment_identity")
            and text.startswith("0.")
            and text[2:].isdigit()
        ):
            text = f"{100 * float(text):g}%"
        return (method + " " if show_method else "") + text

    for datasets in views.values():
        for dataset, view in datasets.items():
            configs = [options.get(r[0], {}) for r in view["runs"]]
            for (_, workflow, std), config in zip(view["runs"], configs):
                ref = defaults.get((dataset, workflow), {})
                values, changes = {}, []
                for k, (method, value) in config.items():
                    methods = {
                        c[k][0]
                        for c, r in zip(configs, view["runs"])
                        if r[1] == workflow and k in c
                    }
                    values[k] = level(k, method, value, len(methods) > 1)
                    if not std and list(map(str, ref.get(k, ()))) != [
                        method,
                        str(value),
                    ]:
                        changes.append(k)
                view.setdefault("labels", []).append(
                    dict(values=values, changes=changes)
                )
