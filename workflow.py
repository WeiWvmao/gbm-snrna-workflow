"""Run from this repository with user-provided inputs."""
import argparse
from pathlib import Path
import subprocess
import sys


def run(script, *args):
    command = ["Rscript", "--vanilla"] if script.endswith(".R") else [sys.executable, "-B"]
    print("Running", script, flush=True)
    subprocess.run([*command, script, *args], check=True)


def expression():
    run("preprocess/run.py", "--manifest", "inputs/libraries.tsv", "--work", "work")


def transfer():
    run("reference/prepare.py", "inputs/GBM_LEAP_annotations_v2.18_12_24.h5ad",
        "work/query_genes.tsv", "work/ref")
    run("reference/to_rds.R", "work/ref")
    run("annotation/run.py")


def chromosomes():
    run("preprocess/profiles.R")
    run("identity/assemble.py", "profiles", "work/libs", "identity/panels.tsv", "work/evidence")
    run("identity/background.py")
    run("identity/assemble.py", "finalize", "work/evidence", "work/aux")


def finalize():
    run("identity/verdict.py", "work/evidence/cells.tsv", "work/evidence/events.tsv",
        "work/evidence/controls.tsv", "work/calls.tsv")
    run("identity/finalize.py")
    print("Completed: work/annotation.tsv", flush=True)


if __name__ == "__main__":
    stages = {f.__name__: f for f in (expression, transfer, chromosomes, finalize)}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=[*stages, "all"])
    args = parser.parse_args()
    if Path.cwd() != Path(__file__).resolve().parent:
        parser.error("Run from the repository root")
    checks = {
        "expression": ["libraries.tsv"],
        "transfer": ["GBM_LEAP_annotations_v2.18_12_24.h5ad"],
        "chromosomes": ["controls.tsv", "software/infercna/R/sysdata.rda",
                        "software/scalop/R/matrix-ops.R",
                        "software/GBM-CARE-WT/R/GBM-CARE-WT_CNA_utils.R"]
    }
    missing = [name for phase, files in checks.items() if args.stage in (phase, "all")
               for name in files if not (Path("inputs") / name).is_file()]
    if missing:
        parser.error("Missing files under inputs/: " + ", ".join(missing) +
                     ". To construct controls first run expression, then see reference/README.md.")
    if args.stage == "all":
        for stage in stages.values():
            stage()
    else:
        stages[args.stage]()
