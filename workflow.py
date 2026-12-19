"""Run the three successive stages from a repository root with private inputs/."""
import argparse
import csv
from pathlib import Path
import subprocess
import sys
from collections import Counter


def rows(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def index(path, key):
    records = {}
    for r in rows(path):
        if not r.get(key) or r[key] in records:
            raise ValueError(f"Missing or repeated {key} in {path}")
        records[r[key]] = r
    if not records:
        raise ValueError(f"No records in {path}")
    return records


def template(stage):
    """One editable row per group. No suggested biological assignment."""
    if stage == "expression":
        fields, labels = ["cluster"], ["branch"]
        source, output = "cells", "branches"
    else:
        fields = ["cluster", "subgroup"]
        labels = ["display", "candidate", "family", "status", "review", "rationale"]
        source, output = "subgroups", "review"
    sizes = Counter(tuple(row[f] for f in fields) for row in rows("work/" + source + ".tsv"))
    with open("work/" + output + ".template.tsv", "x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow([*fields, "n", *labels])
        for k, n in sorted(sizes.items()):
            writer.writerow([*k, n, *([""] * len(labels))])
    print(f"Review work/{output}.template.tsv and save completed inputs/{output}.tsv")


def expand_review():
    approved = {}
    fields = ["display", "candidate", "family", "status", "review"]
    for row in rows("inputs/review.tsv"):
        key = row["cluster"], row["subgroup"]
        if key in approved or not all((row[k] or "").strip() for k in fields + ["rationale"]):
            raise ValueError("Missing review rationale, incomplete or duplicate group")
        approved[key] = row
    obs = index("work/subgroups.tsv", "cell_id")
    sizes = Counter((row["cluster"], row["subgroup"]) for row in obs.values())
    if sizes.keys() != approved.keys() or any(int(approved[k]["n"]) != n for k, n in sizes.items()):
        raise ValueError("Review does not match the current set of groups")
    with open("work/review.tsv", "x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["cell_id", *fields])
        for cell, row in obs.items():
            group = approved[row["cluster"], row["subgroup"]]
            writer.writerow([cell, *(group[k] for k in fields)])


def make_gates(root=Path("work")):
    """Keep the original order, one identity tier per query, before label transfer."""
    cells = index(root / "cells.tsv", "cell_id")
    labels = index(root / "review.tsv", "cell_id")
    calls = index(root / "calls.tsv", "id")
    if cells.keys() != labels.keys() or cells.keys() != calls.keys():
        raise ValueError("Mismatch between expression, review and identity keys")
    result = []
    for key, m in cells.items():
        item, label = calls[key], labels[key]
        if m["library"] != item["library"] or label["display"] != item["display"]:
            raise ValueError("Mismatched library or expression category")
        call = item["call"]
        if call in {"M_support", "M_possible"}:
            lineage = "malignant"
        elif call == "Unresolved":
            lineage = "undetermined"
        elif call == "Other_host" and item["display"] == "Myeloid":
            lineage = "myeloid"
        elif call in {"Glial_host", "Other_host"}:
            lineage = "other"
        else:
            raise ValueError(f"Unexpected identity tier {call!r}")
        result.append([key, m["library"], m["donor"], m["region"], label["family"], lineage, call])
    with (root / "gates.tsv").open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow("cell_id library donor region family lineage tier".split())
        writer.writerows(result)


def run(script, *args):
    command = ["Rscript", "--vanilla"] if script.endswith(".R") else [sys.executable, "-B"]
    print("Running", script, flush=True)
    subprocess.run([*command, script, *args], check=True)


def annotate():
    expand_review()
    run("preprocess/profiles.R")
    run("identity/assemble.py", "profiles", "work/libs", "identity/panels.tsv", "work/evidence")
    run("identity/background.py")
    run("identity/assemble.py", "finalize", "work/evidence", "work/aux")
    run("identity/verdict.py", "work/evidence/cells.tsv", "work/evidence/events.tsv",
        "work/evidence/controls.tsv", "work/calls.tsv")
    make_gates()
    run("reference/prepare.py", "inputs/GBM_LEAP_annotations_v2.18_12_24.h5ad",
        "work/query_genes.tsv", "work/ref")
    run("reference/to_rds.R", "work/ref")
    for branch, name in (("all", "global"), ("malignant", "malignant"), ("myeloid", "myeloid")):
        run("states/transfer.R", branch, "work/ref/reference.rds", "work/ref/labels.tsv",
            "work/query.rds", "work/gates.tsv", "work/ref/features.txt", f"work/{name}.tsv")
    run("states/panel.py", "inputs/nomura.xlsx", "work/query_genes.tsv", "work/panel.tsv")
    run("states/programs.R", "work/query.rds", "work/gates.tsv", "work/panel.tsv", "work/programs.tsv")
    run("states/merge.R", "work/calls.tsv", "work/gates.tsv", "work/global.tsv",
        "work/malignant.tsv", "work/myeloid.tsv", "work/programs.tsv", "work/annotation.tsv")
    print("Completed: work/annotation.tsv")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["expression", "branches", "annotate"])
    stage = p.parse_args().stage
    if Path.cwd() != Path(__file__).resolve().parent:
        p.error("Start in the repository root")
    if stage == "expression":
        run("preprocess/run.py", "--manifest", "inputs/libraries.tsv", "--work", "work")
        template(stage)
    elif stage == "branches":
        run("preprocess/branches.py", "--work", "work", "--groups", "inputs/branches.tsv")
        template(stage)
    else:
        annotate()
