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
    run("review/patterns.py")

def review():
    run("review/prepare.py")
    for model in ("quant", "median"):
        run("review/review.py", model, "work/locked", "work/"+model)
    run("review/export.py")

if __name__ == "__main__":
    stages = {f.__name__: f for f in (expression, transfer, chromosomes, review)}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=stages)
    stages[parser.parse_args().stage]()
