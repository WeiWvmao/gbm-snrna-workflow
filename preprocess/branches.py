"""Review subclusters after supplying one branch per joint expression cluster."""
import argparse
from pathlib import Path

import anndata as ad
import harmonypy
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.utils.extmath import randomized_svd

from run import marker_table, require, save, tsv


BRANCHES = ("Myeloid", "Vascular", "Lymphoid", "Neuron", "Mixed", "Review")


def fit(x, symbols, metadata):
    excluded = ("MT-", "RPS", "RPL", "ENSG", "MALAT1", "NEAT1", "XIST", "RNU")
    use = ((x.getnnz(axis=0) >= max(8, len(metadata) * 0.003))
           & ~symbols.str.startswith(excluded))
    require(use.sum() >= 30, "Too few genes for subclustering")
    a = ad.AnnData(x[:, use])
    a.var_names = symbols[use]
    sc.pp.highly_variable_genes(a, flavor="seurat", n_top_genes=min(2000, a.n_vars))
    z = a.X[:, a.var.highly_variable.to_numpy()].toarray()
    z -= z.mean(axis=0, dtype="d")
    z /= np.maximum(z.std(axis=0, dtype="d"), 0.01)
    np.clip(z, -10, 10, out=z)
    u, s, _ = randomized_svd(z, n_components=30, n_iter=5, random_state=42)
    pcs = u * s
    h = harmonypy.run_harmony(
        pcs, metadata, ["donor", "region"], nclust=min(45, len(metadata) // 70),
        max_iter_harmony=12, max_iter_kmeans=12, random_state=42, theta=2,
        verbose=False
    ).Z_corr.T.astype("f")
    require(h.shape == pcs.shape and np.isfinite(h).all(), "Invalid Harmony embedding")
    graph = ad.AnnData(h)
    graph.obsm["rep"] = h
    sc.pp.neighbors(graph, n_neighbors=18, use_rep="rep", random_state=42)
    sc.tl.leiden(graph, resolution=0.65, flavor="igraph", n_iterations=3,
                 directed=False, random_state=42)
    return graph.obs.leiden.astype(int).to_numpy()


def run(work, groups):
    for name in ("subgroups.tsv", "subgroup_markers.tsv"):
        require(not (work / name).exists(), "Output already exists: " + name)
    m = tsv(work / "cells.tsv")
    genes = pd.Index(tsv(work / "query_genes.tsv").symbol)
    branch = tsv(groups).set_index("cluster", verify_integrity=True).branch
    require(set(branch.index) == set(m.cluster) and
            branch.isin((*BRANCHES, "Other")).all(), "Check cluster/branch mapping")
    m["branch"] = m.cluster.map(branch)
    m["subgroup"] = "not_split"
    rows = []
    for name in BRANCHES:
        selected = m[m.branch == name]
        if len(selected) < 140:
            # At least two Harmony centers are needed with floor(n/70).
            if len(selected):
                print(f"Unsplit: {name} has fewer than two Harmony centers")
            continue
        blocks, keys = [], []
        for lib, batch in selected.groupby("library", sort=False):
            folder = work / "libs" / lib
            idx = pd.Index(tsv(folder / "cells.tsv").cell_id)
            use = idx.get_indexer(batch.cell_id)
            require((use >= 0).all(), "Unknown nucleus")
            require(genes.equals(pd.Index(tsv(folder / "genes.tsv").symbol)), "Gene mismatch")
            x = sparse.load_npz(folder / "expression.npz")
            require(x.shape == (len(idx), len(genes)), "Expression axis mismatch")
            blocks.append(x[use])
            keys.extend(idx[use])
        require(keys == selected.cell_id.tolist(), "Unexpected cell order")
        x = sparse.vstack(blocks, format="csr")
        labels = [f"{name}_{i:02d}" for i in fit(x, genes, selected)]
        m.loc[selected.index, "subgroup"] = labels
        markers = marker_table(x, labels, genes, top=40).rename(columns={"cluster": "subgroup"})
        rows.append(markers)
    save(m[["cell_id", "cluster", "branch", "subgroup"]], work / "subgroups.tsv")
    output = pd.concat(rows) if rows else pd.DataFrame(
        columns=["subgroup", "symbol", "mean_in", "mean_out", "rank_score"]
    )
    save(output, work / "subgroup_markers.tsv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=Path("work"))
    parser.add_argument("--groups", type=Path, default=Path("inputs/branches.tsv"))
    args = parser.parse_args()
    run(args.work, args.groups)
