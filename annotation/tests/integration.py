"""Exercise Seurat and the Python audits on a small, synthetic pair of matrices."""
from pathlib import Path
import subprocess
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite

from annotation import markers, run


def simulate(root):
    rng = np.random.default_rng(21)
    refdir = root / "ref"
    refdir.mkdir()
    symbols = list(dict.fromkeys(g for group in markers.PANEL.values() for g in group))
    symbols.extend(f"synthetic{i}" for i in range(2100 - len(symbols)))
    genes = pd.DataFrame({"gene_id": [f"g{i}" for i in range(len(symbols))], "symbol": symbols})
    run.save(genes, root / "query_genes.tsv")
    run.save(genes.iloc[:2000], refdir / "features.tsv")

    # Match the reference schema without using any biological measurements.
    host = list(run.HOST)
    labels = []
    for i in range(99 * 5):
        j = i % 99
        if j < 28:
            middle, coarse, lineage = f"A{j % 9}", f"G{j % 9 % 4}", "malignant"
        else:
            middle = coarse = host[j % len(host)]
            lineage = "myeloid" if middle == "Myeloid" else "other"
        labels.append((f"r{i}", lineage, middle, f"f{j}", coarse))
    run.save(pd.DataFrame(labels, columns=["cell_id", "lineage", "middle", "fine", "coarse"]),
             refdir / "labels.tsv")
    ref = rng.poisson(.9, size=(len(labels), len(genes)))
    with (root / "ref.mtx").open("wb") as f:
        mmwrite(f, sparse.csr_matrix(ref.T), field="integer", symmetry="general")
    query, tables = [], []
    for j, region in enumerate(["P", "T"]):
        lib = "test-" + region
        x = ref[rng.choice(len(ref), 140)].astype(float)
        query.append(x)
        totals, detected = x.sum(1), (x >= .5).sum(1)
        table = pd.DataFrame(dict(cell_id=[lib + f"|b{i}" for i in range(len(x))],
                                  donor="donor", library=lib, region=region, ambient=0.,
                                  native=totals, native_genes=detected, genes=detected,
                                  mt_pct=.01, doublet_score=.1, umi=totals, cluster=str(j)))
        folder = root / "libs" / lib
        folder.mkdir(parents=True)
        run.save(genes, folder / "genes.tsv")
        run.save(table, folder / "cells.tsv")
        tables.append(table)
        y = sparse.csr_matrix(np.log1p(1e4 * x / totals[:, None]))
        sparse.save_npz(folder / "expression.npz", y)
    cells = pd.concat(tables, ignore_index=True)
    run.save(cells, root / "cells.tsv")
    with (root / "query.mtx").open("wb") as f:
        mmwrite(f, sparse.csr_matrix(np.vstack(query).T), field="real", symmetry="general")
    graph = ad.AnnData(obs=cells.set_index("cell_id"))
    graph.obsp["connectivities"] = sparse.csr_matrix(np.ones((len(cells), len(cells))) - np.eye(len(cells)))
    graph.write_h5ad(root / "graph.h5ad")
    script = root / "build.R"
    script.write_text("""
library(Matrix)
genes <- read.delim("query_genes.tsv")$gene_id
for (k in c("query", "ref")) {
  f <- if (k == "query") "cells.tsv" else "ref/labels.tsv"
  m <- as(readMM(paste0(k, ".mtx")), "CsparseMatrix")
  dimnames(m) <- list(genes, read.delim(f)$cell_id)
  saveRDS(m, if (k == "query") "query.rds" else "ref/reference.rds")
}
""", encoding="utf-8")
    subprocess.run(["Rscript", "--vanilla", script.name], cwd=root, check=True)
    return cells


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        expected = simulate(base)
        run.run(base)
        for filename in ["preliminary.tsv.gz", "review.tsv"]:
            if not markers.table(base / filename).cell_id.equals(expected.cell_id):
                raise AssertionError("Output cell order changed")
        print("Synthetic integration passed")
