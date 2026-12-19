"""Prepare a GBM-space reference from a locally supplied, count-based CSR H5AD."""
import argparse
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite


# Crosswalk derived from the hierarchy shown in de Jong et al., Fig. 1c.
GROUPS = {
    "NPC-OPC-like": ("OPC-like", "OPC-NPC-like", "OPC-neuronal-like"),
    "NPC-neuronal-like": ("NPC-neuronal-like",),
    "AC-gliosis-hypoxia": ("AC-progenitor-like", "AC-gliosis-like", "Gliosis-like", "Hypoxic"),
    "Proliferative": ("Proliferative",),
}
PARENT = {child: parent for parent, names in GROUPS.items() for child in names}


def choose(donor, fine, seed=201219):
    # Preserve original row order and category codes, including for missing-class rescue.
    rng = np.random.default_rng(seed)
    bounds = np.r_[0, np.flatnonzero(donor[1:] != donor[:-1]) + 1, len(donor)]
    rows = []
    for lo, hi in zip(bounds[:-1], bounds[1:]):
        n = max(1, round(.036 * (hi - lo)))
        start = rng.integers(lo, hi - n + 1)
        rows.extend(range(start, start + n))
    for label in np.setdiff1d(fine, fine[rows]):
        rows.append(rng.choice(np.flatnonzero(fine == label)))
    return np.unique(rows)


def read_reference(path):
    with h5py.File(path, "r") as f:
        data = f["X"]
        if data.attrs.get("encoding-type") not in ("csr_matrix", b"csr_matrix"):
            raise ValueError("Expected CSR X with raw counts")
        keys = ("donor_id", "annotation_granular", "annotation_coarse", "cell_status")
        codes = {k: f["obs/" + k + "/codes"][:] for k in keys}
        if any(a.min() < 0 or len(a) != data.attrs["shape"][0] for a in codes.values()):
            raise ValueError("Missing or malformed reference metadata")
        rows = choose(codes["donor_id"], codes["annotation_granular"])
        def values(k):
            return f["obs/" + k + "/categories"].asstr()[:][codes[k][rows]]
        status = values("cell_status")
        if set(status) != {"Malignant", "TME"}:
            raise ValueError("Unexpected cell_status")
        mid = values("annotation_coarse")
        lineage = np.where(status == "Malignant", "malignant", np.where(mid == "Myeloid", "myeloid", "other"))
        coarse = [PARENT[m] if l == "malignant" else m for l, m in zip(lineage, mid)]
        labels = pd.DataFrame(dict(cell_id=["ref" + str(i) for i in rows], lineage=lineage,
                                   fine=values("annotation_granular"), middle=mid, coarse=coarse))
        if labels.drop_duplicates("fine").shape[0] != len(labels.iloc[:, 1:].drop_duplicates()):
            raise ValueError("Inconsistent hierarchy")
        # GBM_LEAP_annotations_v2.18_12_24 uses the raw/var ENSEMBL order.
        genes = f["raw/var/ENSEMBL"].asstr()[:]
        if len(genes) != data.attrs["shape"][1] or len(set(genes)) != len(genes):
            raise ValueError("Unexpected feature axis")
        if "var/ENSEMBL" in f and isinstance(f["var/ENSEMBL"], h5py.Dataset):
            if not np.array_equal(f["var/ENSEMBL"].asstr()[:], genes):
                raise ValueError("X and raw/var axes differ")
        ptr = data["indptr"][:].astype(np.int64)
        chunks = []
        for run in np.split(rows, np.flatnonzero(np.diff(rows) > 1) + 1):
            p = ptr[run[0]:run[-1] + 2]
            sl = slice(p[0], p[-1])
            x = data["data"][sl]
            if not np.all(np.isfinite(x) & (x >= 0) & (x == np.floor(x))):
                raise ValueError("Reference must contain unnormalized, nonnegative counts")
            chunks.append(sparse.csr_matrix((x.astype("f"), data["indices"][sl], p - p[0]),
                                            shape=(len(run), len(genes))))
        X = sparse.vstack(chunks, format="csr")
    X.sum_duplicates()
    X.eliminate_zeros()
    return X, genes, labels


def select_features(X, genes, symbols, n=2000):
    """CP10k variance/mean dispersion, z-scored in 20 expression bins."""
    tot = X.sum(1).A1
    if (tot <= 0).any() or len(tot) < 2:
        raise ValueError("Empty cell or insufficient reference")
    X = X.astype("f", copy=True)
    X.data *= np.repeat(1e4 / tot, np.diff(X.indptr))
    mu = np.asarray(X.sum(axis=0, dtype=np.float64)).ravel() / X.shape[0]
    det = np.bincount(X.indices, minlength=X.shape[1])
    m2 = np.bincount(X.indices, weights=X.data**2, minlength=X.shape[1]) / X.shape[0]
    var = (m2 - mu**2) * X.shape[0] / (X.shape[0] - 1)
    frame = pd.DataFrame(dict(gene_id=genes, det=det, mean=np.log1p(mu),
                              disp=np.log(np.maximum(var, 1e-12) / np.maximum(mu, 1e-12))))
    frame["symbol"] = frame.gene_id.map(symbols)
    keep = frame.symbol.notna() & (frame.det >= 10) & ~frame.symbol.str.startswith(("MT-", "RPS", "RPL"), na=False)
    selected = frame[keep].copy()
    if len(selected) < n:
        raise ValueError(f"Only {len(selected)} eligible features. Check gene IDs")
    grouped = selected.groupby(pd.cut(selected["mean"], 20), observed=True)["disp"]
    selected["scaled"] = ((selected.disp - grouped.transform("mean")) / grouped.transform("std")).fillna(0)
    return selected.sort_values(["scaled", "gene_id"], ascending=[False, True]).head(n)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("h5ad")
    parser.add_argument("query_genes", help="TSV columns gene_id and symbol, all query genes")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    symbols = pd.read_csv(args.query_genes, sep="\t", dtype=str, keep_default_na=False)
    if (symbols[["gene_id", "symbol"]] == "").any().any() or symbols.gene_id.duplicated().any():
        raise ValueError("Missing or duplicate gene annotations")
    X, genes, labels = read_reference(args.h5ad)
    audit = select_features(X, genes, symbols.set_index("gene_id").symbol)
    args.out.mkdir(parents=True)
    labels.to_csv(args.out / "labels.tsv", sep="\t", index=False)
    audit.to_csv(args.out / "features.tsv", sep="\t", index=False)
    (args.out / "features.txt").write_text("\n".join(audit.gene_id) + "\n", encoding="utf-8")
    (args.out / "genes.txt").write_text("\n".join(genes) + "\n", encoding="utf-8")
    mmwrite(args.out / "reference.mtx", X.T, field="integer", symmetry="general")
    print(labels.groupby("lineage").size())


if __name__ == "__main__":
    main()
