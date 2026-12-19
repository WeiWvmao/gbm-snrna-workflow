"""In-memory operations. Matrices use nuclei by genes, unique axes."""
from collections import Counter

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.utils.extmath import randomized_svd


def _check(a):
    if (not a.obs_names.is_unique or not a.var_names.is_unique or
            not sparse.issparse(a.X) or a.n_obs < 1 or
            not np.isfinite(a.X.data).all() or (a.X.data < 0).any()):
        raise ValueError("Expected unique axes and finite nonnegative sparse counts")
    for key in ("library", "patient", "region"):
        if key not in a.obs or a.obs[key].isna().any() or a.obs[key].nunique() != 1:
            raise ValueError(f"Expected one nonmissing {key} per library")


def prepare_library(filtered, singlets):
    """Return all QC records and unnormalized B nuclei BEFORE removing doublets."""
    _check(filtered)
    if not np.equal(filtered.X.data, np.floor(filtered.X.data)).all():
        raise ValueError("Scrublet requires original integer counts")
    ids = pd.Index(singlets)
    if not ids.is_unique or not ids.isin(filtered.obs_names).all():
        raise ValueError("Unmatched or duplicate singlet IDs")
    x = filtered.X.tocsr(copy=True)
    x.sum_duplicates()
    x.eliminate_zeros()
    umi = np.asarray(x.sum(axis=1)).ravel()
    genes = np.diff(x.indptr)
    mito = np.asarray(x[:, filtered.var_names.str.startswith("MT-")].sum(axis=1)).ravel()
    mt = 100.0 * mito / np.maximum(umi, 1)
    keep = filtered.obs_names.isin(ids)
    b = keep & (umi >= 1000) & (genes >= 500) & (mt < 5)
    if not b.any():
        raise ValueError("No nuclei pass initial QC")
    qc = filtered.obs[["library", "patient", "region"]].copy()
    qc.index.name = "cell_id"
    qc = qc.assign(umi=umi, genes=genes, mt_pct=mt, df_keep=keep.astype(int), pass_B=b)
    a = ad.AnnData(x[b], obs=qc.loc[b].copy(), var=filtered.var.copy())
    sc.pp.scrublet(a, expected_doublet_rate=0.06, n_prin_comps=20,
                   use_approx_neighbors=False, threshold=0.25, random_state=42)
    scores = a.obs["doublet_score"]
    if not np.isfinite(scores).all():
        raise ValueError("Nonfinite doublet scores")
    qc["doublet_score"] = scores.reindex(qc.index)
    qc["keep"] = b & qc["doublet_score"].le(0.25)
    a.obs["keep"] = scores.le(0.25)
    return qc, a


def joint_expression(libraries, *, clean):
    """Joint clustering on B (clean=False) or all corrected B (clean=True).

    Supply one ordered AnnData per library. For the clean pass replace X with
    DecontX counts in the original B order. The score gate is applied here.
    Returns graph/embedding AnnData, ordered HVGs and PCA loadings.
    """
    votes, blocks, metadata, seen = Counter(), [], [], set()
    genes = None
    for a in libraries:
        _check(a)
        lib = a.obs["library"].iloc[0]
        if lib in seen or (genes is not None and not genes.equals(a.var_names)):
            raise ValueError("Duplicate library or inconsistent gene axes")
        seen.add(lib)
        genes = a.var_names
        if not a.obs["pass_B"].eq(True).all() or a.obs["pass_B"].isna().any():
            raise ValueError("Input must contain only B nuclei")
        scores = a.obs["doublet_score"].to_numpy()
        if not np.isfinite(scores).all():
            raise ValueError("Missing Scrublet scores")
        selected = scores <= 0.25 if clean else np.ones(a.n_obs, dtype=bool)
        x = a.X.tocsr()[selected].astype(np.float64)
        totals = np.asarray(x.sum(axis=1)).ravel()
        if len(totals) == 0 or min(totals) <= 0:
            raise ValueError("No retained nuclei or zero counts")
        if clean:
            x.data = np.log1p(x.data * np.repeat(1e4 / totals, np.diff(x.indptr))).astype("f")
            x.eliminate_zeros()
            tmp = ad.AnnData(x, var=a.var.copy())
        else:
            tmp = ad.AnnData(a.X.tocsr()[selected], var=a.var.copy())
            sc.pp.normalize_total(tmp, target_sum=10000)
            sc.pp.log1p(tmp)
            scale = np.float32(10000) / totals.astype("f")
            x.data = np.log1p(x.data.astype("f") * np.repeat(scale, np.diff(x.indptr)))
        sc.pp.highly_variable_genes(tmp, n_top_genes=2500, flavor="seurat")
        votes.update(genes[tmp.var.highly_variable])
        blocks.append(x)
        meta = a.obs.loc[selected].copy()
        if clean:
            meta["native"] = totals
        metadata.append(meta)
    excluded = set("VWF P2RY12 AQP4 EGFR MBP RBFOX3 PCDH15 CD3D".split())
    hvg = [gene for gene, _ in votes.most_common()
           if not gene.startswith(("MT-", "RPS", "RPL")) and gene not in excluded][:3200]
    if len(hvg) < 3200:
        raise ValueError("Insufficient HVGs for the specified joint fit")
    obs = pd.concat(metadata)
    if not obs.index.is_unique:
        raise ValueError("Use globally unique cell_id values across libraries")
    idx = genes.get_indexer(hvg)
    z = sparse.vstack([block[:, idx] for block in blocks]).toarray().astype("f", copy=False)
    z -= z.mean(axis=0, dtype="d")
    z /= np.maximum(z.std(axis=0, dtype="d"), 0.01)
    np.clip(z, -10, 10, out=z)
    u, s, loadings = randomized_svd(z, n_components=36, n_iter=4, random_state=42)
    pcs = u * s
    import harmonypy
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=5, user_api="blas"):
        corrected = harmonypy.run_harmony(
            pcs, obs, ["patient", "region"], nclust=55, theta=2, random_state=42,
            max_iter_harmony=12, max_iter_kmeans=12, verbose=False
        ).Z_corr.T.astype("f")
    if corrected.shape != pcs.shape or not np.isfinite(corrected).all():
        raise ValueError("Unexpected Harmony result. Check harmonypy version and axes.")
    graph = ad.AnnData(obs=obs)
    graph.obsm["X_pca"] = pcs
    graph.obsm["X_harmony"] = corrected
    sc.pp.neighbors(graph, n_neighbors=18, use_rep="X_harmony", random_state=42)
    for name, resolution in (("cluster", 1.1), ("fine", 2.2)):
        if name == "fine" and not clean:
            continue
        sc.tl.leiden(graph, key_added=name, resolution=resolution, flavor="igraph",
                     n_iterations=3, directed=False, random_state=42)
    if clean:
        sc.tl.umap(graph, random_state=42, maxiter=125, min_dist=0.32)
    return graph, hvg, loadings
