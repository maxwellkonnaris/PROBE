"""Full-length evidence for features not reported by a finished workflow."""

from collections import Counter, defaultdict

from . import spread, study, tables


def native_profiles(root, sections, matrices):
    """Keep native variants and their support before shared-window aggregation."""
    profiles = defaultdict(lambda: defaultdict(Counter))
    source = root / "native_counts.tsv"
    if not source.is_file():
        return profiles
    runs = {
        r["run"]: d
        for d, rows in study.main_runs(
            sections["design"], sections["run_status"]
        ).items()
        for r in rows
    }
    shared = {(r["run"], r["feature"]): r["shared"] for r in sections["feature_map"]}
    for row in tables.rows(source):
        run, seq = row["run"], row["feature"]
        if (
            run not in runs
            or row.get("stage", "final") != "final"
            or row["sample"] not in matrices[run]["final"]
        ):
            continue
        f = shared.get((run, seq), seq)
        n = float(row["count"])
        if n > 0 and f not in spread.RESERVED:
            profiles[runs[run]][f][run, seq] += n
    return profiles


def global_distance(query):
    """Myers bit-vector global edit distance, unit cost per changed or gapped base."""
    masks = defaultdict(int)
    for i, base in enumerate(query):
        masks[base] |= 1 << i
    last = 1 << (len(query) - 1)

    def distance(target):
        score, positive, negative = len(query), -1, 0
        for base in target:
            equal = masks[base]
            vertical = equal | negative
            horizontal = (((equal & positive) + positive) ^ positive) | equal
            plus = negative | ~(horizontal | positive)
            minus = positive & horizontal
            score += bool(plus & last) - bool(minus & last)
            plus = (plus << 1) | 1
            positive = (minus << 1) | ~(vertical | plus)
            negative = plus & vertical
        return score

    return distance


def cutoff(w, config):
    key = {"OTU": "identity", "mothur": "cutoff"}.get(w)
    if key not in config:
        return None
    value = config[key][1]
    try:
        n = float(value.rstrip("%"))
    except ValueError:
        return None
    if value.endswith("%"):
        n /= 100
    if 0 < n < 1:
        return n if w == "OTU" else 1 - n
    return None


def matches(dataset, profiles, mapping, panel, configs, mean, found):
    variants = defaultdict(Counter)
    targets = defaultdict(dict)
    workflows = {r: w for w, runs in panel.items() for r in runs}
    limits = defaultdict(list)
    for f, values in profiles.items():
        key = mapping.get(f, f)
        for (run, seq), count in values.items():
            w = workflows.get(run)
            if w in panel and seq and not set(seq.upper()) - set("ACGT"):
                variants[key][seq] += count
                targets[w][seq] = key
                limit = cutoff(w, configs[run])
                if limit is not None:
                    limits[w, seq].append(limit)
    for f in sorted(variants):
        if mean[f] < 0.001:
            continue
        query = min(variants[f], key=lambda s: (-variants[f][s], s))
        distance = global_distance(query.upper())
        for w in panel:
            if found[w][f] or not targets[w]:
                continue
            best = None
            for seq, target in targets[w].items():
                length = max(len(query), len(seq))
                if best and abs(len(query) - len(seq)) / length > best[0]:
                    continue
                edits = distance(seq.upper())
                candidate = (edits / length, edits, target, seq)
                if best is None or candidate < best:
                    best = candidate
            fraction, edits, target, seq = best
            identity = 1 - fraction
            name = f"{target} ({identity:.1%} identical)"
            if identity < 0.97:
                note = "no close relative reported"
            elif any(identity >= limit for limit in limits[w, seq]):
                note = "probably counted with " + name
            else:
                note = "closest reported sequence: " + name
            yield dict(
                dataset=dataset,
                feature=f,
                workflow=w,
                sequence=query,
                closest_feature=target,
                closest_sequence=seq,
                identity_pct=100 * identity,
                differing_bases=edits,
                cause=f"{w}: {note}",
            )
