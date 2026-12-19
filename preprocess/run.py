"""Prepare matrices from paired single-modality 10x H5 libraries."""
import argparse
import gzip
import os
from pathlib import Path
import subprocess
import tempfile

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from expression import joint_expression, prepare_library


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def tsv(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def save(df, path, index=False):
    df.to_csv(path, sep="\t", index=index)


def read_10x(path, library):
    with h5py.File(path) as data:
        g = data["matrix"]
        shape = tuple(int(n) for n in g["shape"][:])
        if "feature_type" in g["features"]:
            require((g["features/feature_type"].asstr()[:] == "Gene Expression").all(),
                    "Expected RNA-only feature axis")
        genes = pd.DataFrame({"gene_id": g["features/id"].asstr()[:],
                              "symbol": g["features/name"].asstr()[:]})
        ids = pd.Index([library + "|" + b for b in g["barcodes"].asstr()[:]], name="cell_id")
        x = sparse.csr_matrix((g["data"][:], g["indices"][:], g["indptr"][:]),
                              shape=shape[::-1])
    require(ids.is_unique and len(ids) == x.shape[0] and genes.gene_id.is_unique
            and len(genes) == x.shape[1] and genes.ne("").all().all(), "Invalid 10x axes")
    x.sum_duplicates()
    x.eliminate_zeros()
    x.sort_indices()
    return x, ids, genes


def export_counts(base, prefix, x):
    x = x.tocsr()
    for suffix, values in ((".x", x.data), (".p", x.indptr), (".i", x.indices)):
        converted = values.astype("<i4")
        require((converted >= 0).all() and np.array_equal(values, converted),
                "Counts and sparse indices must be nonnegative int32")
        converted.tofile(base / (prefix + suffix))


def run_r(task, directory, destination):
    tmp = str(directory)
    subprocess.run(["Rscript", "--vanilla", str(Path(__file__).with_name("bridge.R").resolve()),
                    task, tmp, str(destination)], check=True,
                   env={**os.environ, "TMPDIR": tmp, "TMP": tmp, "TEMP": tmp})


def fit_one(row, a, genes, filtered, pre, stage, originals):
    with tempfile.TemporaryDirectory(dir=stage) as directory:
        base = Path(directory)
        raw, barcodes, features = read_10x(row.raw_h5, row.library)
        require(originals.equals(features), "Raw/filtered gene IDs, symbols or order differ")
        for name, ids in (("raw.ids", barcodes), ("filtered.ids", filtered),
                          ("genes", genes.gene_id)):
            (base / name).write_text("\n".join(ids) + "\n", encoding="utf-8")
        export_counts(base, "raw", raw)
        export_counts(base, "B", a.X)
        del raw
        info = pd.DataFrame({"cell_id": a.obs_names,
                             "cluster": pre.obs.loc[a.obs_names, "cluster"].astype(int).values,
                             "keep": a.obs.keep.astype(int).values})
        save(info, base / "pre.tsv")
        run_r("fit", base, stage / (row.library + ".rds"))
        y = sparse.csr_matrix((np.fromfile(base / "native.x", dtype="<f8"),
                               np.fromfile(base / "native.i", dtype="<i4"),
                               np.fromfile(base / "native.p", dtype="<i4")), shape=a.shape)
        y.check_format(full_check=True)
        require(np.isfinite(y.data).all() and y.min() >= 0 and (y - a.X).max() <= 1e-8,
                "Invalid native counts")
        native = np.asarray(y.sum(axis=1)).ravel()
        require((native > 0).all(), "Empty corrected nucleus")
        a.obs["ambient"] = 1 - native / a.obs.umi.to_numpy()
        a.obs["native_genes"] = np.asarray((y >= 0.5).sum(axis=1)).ravel()
        a.X = y


def marker_table(x, groups, symbols, top=50):
    """Descriptive mean contrasts for manual review. No cell-level p-values."""
    codes, labels = pd.factorize(groups, sort=True)
    require((codes >= 0).all() and len(groups) == x.shape[0], "Invalid expression groups")
    cols = ["cluster", "symbol", "mean_in", "mean_out", "rank_score"]
    if len(labels) < 2:
        return pd.DataFrame(columns=cols)
    g = sparse.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))),
                          shape=(len(labels), len(codes)))
    sums = (g @ x).toarray()
    squares = (g @ x.power(2)).toarray()
    n = np.bincount(codes)
    rows = []
    for i, label in enumerate(labels):
        a, b = n[i], len(codes) - n[i]
        mean_in = sums[i] / a
        mean_out = (sums.sum(0) - sums[i]) / b
        var_in = squares[i] / a - mean_in ** 2
        var_out = (squares.sum(0) - squares[i]) / b - mean_out ** 2
        rank = (mean_in - mean_out) / np.sqrt(np.maximum(var_in / a + var_out / b, 1e-12))
        for j in np.argsort(-rank)[:top]:
            rows.append((label, symbols[j], mean_in[j], mean_out[j], rank[j]))
    return pd.DataFrame(rows, columns=cols)


def manifest(path):
    df = tsv(path)
    needed = ["library", "donor", "region", "filtered_h5", "raw_h5", "singlets"]
    require(len(df) and df[needed].ne("").all().all(), "Incomplete manifest")
    require(df.library.str.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*").all() and
            df.library.str.lower().is_unique, "Invalid or duplicate library")
    require(df.region.isin(["P", "T"]).all() and
            not df.duplicated(["donor", "region"]).any() and
            df.groupby("donor").size().eq(2).all(), "Require one P and T per donor")
    for col in needed[3:]:
        df[col] = [(path.parent / p).resolve(strict=True) for p in df[col]]
        require(df[col].is_unique, "Repeated library input in " + col)
    return df[needed]


def run(args, stage):
    samples = manifest(args.manifest)
    genes = tsv(args.genes)[["gene_id", "symbol"]] if args.genes else None
    libraries, filtered = {}, {}
    originals = None
    work = args.work
    for row in samples.itertuples(index=False):
        print("QC", row.library, flush=True)
        folder = work / "libs" / row.library
        folder.mkdir(parents=True)
        x, ids, features = read_10x(row.filtered_h5, row.library)
        if originals is None:
            originals = features.copy()
        require(features.equals(originals), "Gene IDs, names or order differ across libraries")
        if genes is None:
            genes = features.copy()
            genes["symbol"] = ad.utils.make_index_unique(pd.Index(genes.symbol))
        require(genes.gene_id.equals(features.gene_id) and genes.symbol.is_unique
                and genes.symbol.ne("").all(), "Check gene IDs, order, and symbols")
        filtered[row.library] = ids
        obs = pd.DataFrame({"library": row.library, "patient": row.donor, "region": row.region},
                           index=ids)
        a = ad.AnnData(x, obs=obs, var=genes.set_index("symbol"))
        opener = gzip.open if row.singlets.suffix.lower() == ".gz" else open
        with opener(row.singlets, "rt", encoding="utf-8-sig") as f:
            singlets = [row.library + "|" + line.strip() for line in f if line.strip()]
        records, libraries[row.library] = prepare_library(a, singlets)
        save(records.rename(columns={"patient": "donor"}), folder / "qc.tsv", index=True)
        save(genes, folder / "genes.tsv")
        del x, a
    save(genes, work / "query_genes.tsv")
    pre, hvg, _ = joint_expression(libraries.values(), clean=False)
    save(pd.DataFrame({"symbol": hvg}), work / "hvg_raw.tsv")
    save(pre.obs[["cluster"]].rename_axis("cell_id"), work / "preclusters.tsv", index=True)
    for row in samples.itertuples(index=False):
        print("DecontX", row.library, flush=True)
        fit_one(row, libraries[row.library], genes, filtered[row.library], pre, stage, originals)
    del pre
    graph, hvg, loadings = joint_expression(libraries.values(), clean=True)
    save(pd.DataFrame({"symbol": hvg}), work / "hvg_clean.tsv")
    np.save(work / "pca_loadings.npy", loadings)
    cells = graph.obs.rename(columns={"patient": "donor", "cluster": "coarse", "fine": "cluster"})
    cells = cells[["library", "donor", "region", "ambient", "native_genes", "native",
                   "cluster", "coarse", "umi", "genes", "mt_pct", "doublet_score"]].copy()
    cells.index.name = "cell_id"
    # The fine expression labels are local IDs, not biological classes.
    cells["cluster"] = cells.cluster.astype(int).map(lambda i: f"E{i + 1:03d}")
    cells["umap_1"], cells["umap_2"] = graph.obsm["X_umap"].T
    save(cells, work / "cells.tsv", index=True)
    graph.obs = cells.copy()
    graph.write_h5ad(work / "graph.h5ad")
    del graph
    blocks = []
    for lib in samples.library:
        a = libraries.pop(lib)
        sub = cells.loc[cells.library == lib]
        require(sub.index.equals(a.obs_names[a.obs.keep]), "Final cell order changed")
        y = a.X[a.obs.keep.to_numpy()].tocsr()
        y.data = np.log1p(y.data * np.repeat(1e4 / sub.native.to_numpy(),
                                             np.diff(y.indptr))).astype("f")
        y.eliminate_zeros()
        blocks.append(y)
        folder = work / "libs" / lib
        sparse.save_npz(folder / "expression.npz", y)
        save(sub, folder / "cells.tsv", index=True)
    x = sparse.vstack(blocks, format="csr")
    del blocks
    save(marker_table(x, cells.cluster, genes.symbol.to_numpy()), work / "markers.tsv")
    del x
    run_r("combine", stage, work)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", type=Path, default=Path("inputs/libraries.tsv"))
    p.add_argument("--genes", type=Path)
    p.add_argument("--work", type=Path, default=Path("work"))
    args = p.parse_args()
    args.work = args.work.resolve()
    args.work.mkdir(parents=True, exist_ok=True)
    require(not any(args.work.iterdir()), "Use an empty output directory")
    with tempfile.TemporaryDirectory(dir=args.work) as temp:
        run(args, Path(temp))
