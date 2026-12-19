"""Paired-region evidence rules for RNA profiles. Python 3.10+, no dependencies."""
import argparse
import csv
import gzip
import math
from collections import Counter, defaultdict
from pathlib import Path


MARKERS = ("AS OPC MY EC OL NEU EarlyGlia GP AC NPC MES React Cycle Mitotic "
           "Replication RTK Peri SMC Fib TNK T B CD4 CD8 NK").split()
DISPLAY = {"Glia", "Myeloid", "Neuron", "Oligo", "Vascular", "Lymphoid", "Review"}


def number(text):
    x = float(text)
    if not math.isfinite(x):
        raise ValueError("non-finite evidence")
    return x


def fraction(text):
    x = number(text)
    if not 0 <= x <= 1:
        raise ValueError("expected a fraction in [0, 1]")
    return x


def vector(row, key):
    values = [number(v) for v in row[key].split(",")]
    if len(values) != 22:
        raise ValueError(f"{key} must contain autosomes 1 through 22")
    return values


def rows(path, fields, windows=None):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        names = reader.fieldnames or []
        missing = set(fields.split()).difference(names)
        if missing or len(set(names)) != len(names):
            raise ValueError(f"duplicate or missing columns {sorted(missing)}")
        if windows is not None:
            keys = [s for s in names if s.startswith("w_")]
            if windows and set(keys) != set(windows):
                raise ValueError("different 10 Mb windows in cells and events")
            if not windows:
                windows.extend(keys)
                if {int(k.split("_")[1]) for k in keys} != set(range(1, 23)):
                    raise ValueError("10 Mb windows must cover all autosomes")
        for row in reader:
            if None in row or any(not v or not v.strip() for v in row.values()):
                raise ValueError(f"missing or malformed field on row {reader.line_num}")
            yield row
        if reader.line_num < 2:
            raise ValueError("empty input table")


def unit_curve(x):
    avg = sum(x) / len(x)
    centered = [v - avg for v in x]
    norm = max(math.sqrt(sum(v * v for v in centered)), 1e-12)
    return [v / norm for v in centered]


def templates(path, windows):
    """Keep local events even when the group is not fit to serve as a template."""
    local, sources, pairing = {}, defaultdict(dict), {}
    for r in rows(path, "library donor region pattern n review_frac my ec tnk margin extra", windows):
        lib, group = r["library"], r["pattern"]
        pair = r["donor"], r["region"]
        if pairing.setdefault(lib, pair) != pair or pair[1] not in {"P", "T"}:
            raise ValueError("inconsistent donor or region")
        if (lib, group) in local or group == "." or int(r["n"]) < 1:
            raise ValueError("invalid or duplicate local pattern")
        values = zip(*(vector(r, k) for k in ("my", "ec", "tnk", "margin", "extra")))
        events = {(j if my > 0 else -j) for j, (my, *checks) in enumerate(values, 1)
                  if abs(my) >= 0.15 and all(my * v > 0 for v in checks)}
        local[lib, group] = events
        curve = unit_curve([number(r[k]) for k in windows])
        if fraction(r["review_frac"]) < 0.2 and int(r["n"]) >= 50 and events:
            sources[lib][group] = (events, curve)
    reverse = {pair: lib for lib, pair in pairing.items()}
    if len(reverse) != len(pairing):
        raise ValueError("expected one library per donor and region")
    paired = {}
    for lib, (donor, region) in pairing.items():
        opposite = reverse.get((donor, "P" if region == "T" else "T"))
        if not opposite or not sources[opposite]:
            raise ValueError(f"no eligible opposite-region template for {lib}")
        paired[lib] = opposite
    return local, sources, paired


def directed(y, events):
    return sum(max(-0.5, min(0.5, y[abs(j) - 1])) * (1 if j > 0 else -1)
               for j in sorted(events)) / math.sqrt(len(events))


def q95(values):
    """Linear interpolation at 95% of cumulative weight, one vote per donor."""
    if not values:
        raise ValueError("missing AS or OPC controls")
    counts = Counter(donor for _, donor in values)
    threshold = 0.95 * len(counts)
    total = 0.0
    previous = min(values)[0]
    for x, donor in sorted(values):
        weight = 1 / counts[donor]
        if total + weight >= threshold:
            return previous + (x - previous) * (threshold - total) / weight
        total += weight
        previous = x
    return previous


def calibrate(path, sources):
    scores = defaultdict(list)
    for row in rows(path, "source donor kind y"):
        y = vector(row, "y")
        if row["kind"] not in {"AS", "OPC"}:
            raise ValueError("expected AS or OPC controls")
        for lib, groups in sources.items():
            best = max(directed(y, e) for e, _ in groups.values())
            scores[lib, row["kind"]].append((best, (row["source"], row["donor"])))
    return {lib: max(q95(scores[lib, k]) for k in ("AS", "OPC")) for lib in sources}


def decide(row, shared, own, no_local, weak_score, cross, strong_one, passed):
    """Ordered branches. Do not feed the resulting labels back into references."""
    d = row["display"]
    if d not in DISPLAY or row["review"] not in {"0", "1"}:
        raise ValueError("invalid display or review")
    m = {k: int(row[k + "_det"]) for k in MARKERS}
    if min(m.values()) < 0:
        raise ValueError("negative marker count")
    glia = d == "Glia"
    if (row["review"] == "1" or d == "Review" or row["status"] == "low"
            or fraction(row["ambient"]) >= 0.2 or int(row["native_genes"]) < 300):
        return "Unresolved", "quality_or_review"
    if glia and max(m["MY"], m["EC"]) >= 4:
        return "Unresolved", "mixed_lineage"

    def high(keys):
        return max(m[k] for k in keys.split())

    if not glia:
        markers = {"Myeloid": "MY", "Neuron": "NEU", "Oligo": "OL",
                   "Vascular": "EC Peri SMC Fib", "Lymphoid": "TNK T B CD4 CD8 NK"}
        if cross:
            return "Unresolved", "paired_conflict"
        if high(markers[d]) >= 2:
            return "Other_host", "other_lineage"
        return "Unresolved", "sparse_other"

    cycle = high("Cycle Mitotic Replication") >= 2
    program = cycle or m["RTK"] >= 2 or high("GP EarlyGlia NPC AC MES React") >= 3
    compatible = program or high("AS OPC EarlyGlia GP AC NPC MES React") >= 2
    if not compatible:
        return "Unresolved", "sparse_glia"
    if passed:
        return "M_support", "shared_multi"
    if own >= 2 and (shared or cross):
        return "M_possible", "local_multi_with_pair"
    if program and strong_one:
        return "M_possible", "strong_one_with_program"
    if program and shared and cross:
        return "M_possible", "paired_multi_with_program"
    family = row["family"]
    if (family in {"AS", "OPC"} and m[family] >= 3 and no_local and not cross
            and weak_score and not cycle and m["RTK"] < 2):
        return "Glial_host", "lineage_with_weak_panel"
    return "Unresolved", "insufficient_or_conflicting"


def classify(row, windows, local, groups, cutoff):
    x = [number(row[k]) for k in windows]
    curve = unit_curve(x)
    signs = defaultdict(list)
    for key, v in zip(windows, x):
        signs[int(key.split("_")[1])].append(v)
    hits, strong = set(), set()
    refs = zip(*(vector(row, k) for k in ("my", "ec", "tnk")))
    for j, (my, ec, tnk) in enumerate(refs, 1):
        # Exactly neutral windows are not losses.
        coh = sum(v * my > 0 for v in signs[j]) / len(signs[j])
        if abs(my) >= 0.10 and coh >= 0.5 and (my * ec > 0 or my * tnk > 0):
            event = j if my > 0 else -j
            hits.add(event)
            if abs(my) >= 0.20:
                strong.add(event)
    y = vector(row, "y")
    own = hits & local
    best_score = -math.inf
    shared = 0
    passed = []
    cross = strong_one = False
    for group, (events, template) in groups.items():
        score = directed(y, events)
        corr = sum(a * b for a, b in zip(curve, template))
        joint = own & events
        shared = max(shared, len(joint))
        best_score = max(best_score, score)
        if score >= cutoff and corr > 0:
            cross |= len(hits & events) >= 2
            strong_one |= bool(joint & strong)
            if len(joint) >= 2:
                passed.append((corr, group, joint))
    call, reason = decide(row, shared, len(own), not local, best_score < cutoff,
                          cross, strong_one, bool(passed))
    _, match, joint = max(passed, default=(0, ".", set()), key=lambda p: p[0])
    evidence = ",".join(f"{j:+d}" for j in sorted(joint, key=abs)) or "."
    return call, reason, len(own), shared, int(cross), best_score, cutoff, match, evidence


def run(cells, events, controls, output):
    windows = []
    local, sources, paired = templates(events, windows)
    limits = calibrate(controls, sources)
    fields = ("id library display family pattern review status ambient native_genes my ec tnk y "
              + " ".join(k + "_det" for k in MARKERS))
    seen = set()
    out = Path(output)
    with out.open("x", encoding="utf-8", newline="") as f:
        try:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(("id library display call reason own_hits shared_hits cross_multi "
                             "best_score q95 matched_library passed_pattern passed_events local_events").split())
            for r in rows(cells, fields, windows):
                key, lib, group = r["id"], r["library"], r["pattern"]
                if key in seen or ((group != ".") != (r["display"] == "Glia")):
                    raise ValueError("duplicate id or pattern/display mismatch")
                seen.add(key)
                opposite = paired[lib]
                own = local[lib, group] if group != "." else set()
                result = classify(r, windows, own, sources[opposite], limits[opposite])
                writer.writerow([key, lib, r["display"], *result[:-2], opposite, *result[-2:], len(own)])
        except Exception:
            f.close()
            out.unlink()
            raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("cells", "events", "controls", "output"):
        parser.add_argument(arg)
    run(**vars(parser.parse_args()))
