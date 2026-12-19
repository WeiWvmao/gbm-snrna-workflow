"""Rebuild non-tumour controls from source H5AD counts and published labels.

Run from the new project root. Only the query gene dictionary is shared with
the study cohort. Cell selections are independent of all tumour measurements.
"""
from pathlib import Path
import argparse
import sys
import h5py
import numpy as np
import pandas as pd
from scipy import sparse


def field(col):
    if isinstance(col, h5py.Dataset):
        return col.asstr()[:]
    ids = col["codes"][:].astype("int64")
    values = col["categories"].asstr()[:]
    if ids.min() < 0 or ids.max() >= len(values):
        raise ValueError(f"Missing or invalid codes in {col.name}")
    return values[ids]


def census(lib, group, h):
    if h.empty or h.donor.nunique() != 1 or h.condition.nunique() != 1:
        raise ValueError(f"Ambiguous identity/condition in {lib}")
    d = dict(source=group, library=lib, donor=h.donor.iloc[0], condition=h.condition.iloc[0],
             n=len(h), median_umi=h.umi.median())
    d.update({k: int((h.kind == k).sum()) for k in ("MG", "EC", "AS", "OPC")})
    return d


def raw_csr(f, nrows, ncols):
    for name in ("X", "layers/counts"):
        if name not in f:
            continue
        a = f[name]
        if a.attrs.get("encoding-type") not in ("csr_matrix", b"csr_matrix"):
            continue
        if tuple(a.attrs["shape"]) != (nrows, ncols):
            raise ValueError(f"Check shape in {f.filename}")
        subset = a["data"][:1000000]
        if not np.isfinite(subset).all() or (subset < 0).any() or (subset != np.rint(subset)).any():
            continue
        ptr = a["indptr"][:].astype(np.int64)
        if len(ptr) != nrows + 1 or ptr[0] != 0 or ptr[-1] != len(a["data"]) or (
                ptr[-1] != len(a["indices"]) or np.any(np.diff(ptr) < 0)):
            raise ValueError("Bad CSR pointers")
        print("Raw", f.filename, name, nrows, ncols, flush=True)
        return a, ptr
    raise ValueError(f"No integer CSR matrix on var axis in {f.filename}. Check source counts.")


def validate(x):
    if (not np.isfinite(x.data).all() or (x.data < 0).any() or (x.data > 2147483647).any()
            or np.any(x.data != np.rint(x.data))):
        raise ValueError("Non-integer, negative or out-of-range values in raw counts")
    x.sum_duplicates()
    x.eliminate_zeros()
    x.sort_indices()
    if np.any(x.sum(axis=1).A1 <= 0):
        raise ValueError("Empty nucleus")
    return x.astype("int32", copy=False)


def sample_siletti(root, symbols):
    rng = np.random.default_rng(1761)
    pieces, tables, axis = [], [], None
    for group in ("non_neuronal_cells", "neurons"):
        path = root / "raw" / f"HumanBrainCellAtlas_v1_All_{group}.h5ad"
        with h5py.File(path) as f:
            label = field(f["obs/cell_type"])
            donors, sites = field(f["obs/donor_id"]), field(f["obs/ROIGroupCoarse"])
            ids = pd.Index(field(f["var/_index"])).str.split(".").str[0]
            if not ids.is_unique:
                raise ValueError("Siletti Ensembl IDs are not unique")
            a, ptr = raw_csr(f, len(label), len(ids))
            valid = np.diff(ptr) >= 300
            if group == "non_neuronal_cells":
                lineage = pd.Series(label).map({
                    "astrocyte": "AS", "oligodendrocyte precursor cell": "OPC",
                    "oligodendrocyte": "OL", "microglial cell": "MG", "endothelial cell": "EC",
                    "pericyte": "Mural", "fibroblast": "Fibro"
                }).fillna("skip").to_numpy()
            else:
                lineage = np.repeat("NEU", len(label))
            selected = []
            for donor in sorted(set(donors)):
                for k in sorted(set(lineage) - {"skip"}):
                    cap = 220 if k in {"AS", "OPC"} else (80 if k == "NEU" else 100)
                    for cortex in (False, True):
                        pool = np.flatnonzero(valid & (donors == donor) & (lineage == k)
                                              & ((sites == "Cerebral cortex") == cortex))
                        if len(pool):
                            selected.extend(rng.choice(pool, min(cap, len(pool)), replace=False))
            j = np.array(sorted(selected), dtype="int64")
            if len(j) == 0 or (np.diff(j) < 1).any():
                raise ValueError("Empty or duplicate Siletti selection")
            # Keep original row numbers for audit. Never materialize the full atlas.
            data, cols = a["data"], a["indices"]
            starts = ptr[j]
            ends = ptr[j + 1]
            x = sparse.csr_matrix(
                (np.concatenate([data[s:e] for s, e in zip(starts, ends)]),
                 np.concatenate([cols[s:e] for s, e in zip(starts, ends)]),
                 np.r_[0, np.cumsum(ends - starts)]), shape=(len(j), len(ids)))
            x = validate(x)
            tables.append(pd.DataFrame(dict(cell_id=[group + "_" + str(i) for i in j],
                                            kind=lineage[j], donor=donors[j], region=sites[j],
                                            condition="Healthy", umi=x.sum(axis=1).A1,
                                            original_row=j, original_label=label[j])))
            # The UMI denominator above uses every original gene.
            keep = ids.intersection(symbols.index, sort=False)
            if axis is not None:
                keep = axis.intersection(keep, sort=False)
                pieces = [m[:, axis.get_indexer(keep)] for m in pieces]
            axis = keep
            if not len(axis):
                raise ValueError("No overlap between Siletti and query gene IDs")
            pieces.append(x[:, ids.get_indexer(axis)])
    h = pd.concat(tables, ignore_index=True)
    h["lib"] = h.donor
    return h, sparse.vstack(pieces, format="csr"), pd.Index(symbols.loc[axis])


def read_ms(root):
    path = root / "raw/annotations/GSE279180_sn_atlas.h5ad"
    with h5py.File(path) as f:
        h = pd.DataFrame({k: field(f["obs"][k]) for k in
                          ["sample_id", "patient_id", "celltype", "lesion_type", "_index"]})
        h["lib"] = h.sample_id
        h["kind"] = h.celltype
        h["condition"] = h.lesion_type
        h["donor"] = h.patient_id.str.split().str[0]
        # Replicate lesion blocks may have different suffixes. Record the original
        # label to audit the first-token donor match before building thresholds.
        print("MS donor key audit", h.groupby("donor").patient_id.nunique().to_dict())
        h["cell_id"] = h["_index"]
        h["original_row"] = np.arange(len(h))
        genes = pd.Index(field(f["var/_index"]))
        a, ptr = raw_csr(f, len(h), len(genes))
        x = validate(sparse.csr_matrix((a["data"][:], a["indices"][:], ptr), shape=(len(h), len(genes))))
        h["umi"] = x.sum(axis=1).A1
    return h, x, genes


def write_group(root, group, data, records):
    h, x, genes = data
    if x.shape != (len(h), len(genes)) or not h.cell_id.is_unique or not genes.is_unique:
        raise ValueError("Invalid external axes")
    if h[["cell_id", "lib", "kind", "donor", "condition"]].isna().any().any():
        raise ValueError("Missing external metadata")
    if "" in genes or h.umi.min() < 1:
        raise ValueError("Invalid gene or UMI fields")
    for i, (lib, tab) in enumerate(h.groupby("lib", sort=True)):
        d = census(lib, group, tab)
        d["folder"] = ""
        if d["MG"] > 0 and d["EC"] > 0:
            folder = root / f"{group}_{i:03d}"
            folder.mkdir()
            d["folder"] = str(folder)
            tab.to_csv(folder / "cells.tsv", sep="\t", index=False)
            pd.DataFrame({"symbol": genes}).to_csv(folder / "genes.tsv", sep="\t", index=False)
            sparse.save_npz(folder / "counts.npz", x[tab.index].tocsr(), compressed=True)
        records.append(d)
        print("Control", d, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("genes", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--sil", default=Path("inputs/siletti"), type=Path)
    p.add_argument("--ms", default=Path("inputs/ms"), type=Path)
    args = p.parse_args()
    print(sys.version, "h5py", h5py.__version__, "pandas", pd.__version__, "numpy", np.__version__)
    g = pd.read_csv(args.genes, sep="\t", dtype=str, keep_default_na=False)
    if (not g.symbol.is_unique or not g.gene_id.is_unique
            or g[["gene_id", "symbol"]].eq("").any().any()):
        raise ValueError("Ambiguous query gene identifiers")
    keys = g.assign(key=g.gene_id.str.split(".").str[0])
    sy = keys.drop_duplicates("key", keep=False).set_index("key").symbol
    root = args.output
    root.mkdir(parents=True, exist_ok=False)
    records = []
    write_group(root, "Siletti", sample_siletti(args.sil, sy), records)
    write_group(root, "MSatlas", read_ms(args.ms), records)
    qc = pd.DataFrame(records)
    qc.to_csv(root / "control_qc.tsv", sep="\t", index=False)
    manifest = qc[qc.folder != ""]
    for source in ("Siletti", "MSatlas"):
        keep = manifest[manifest.source == source]
        if keep.empty or (keep[["AS", "OPC"]].max(axis=0) < 20).any():
            raise ValueError("Insufficient AS / OPC in " + source)
    manifest[["source", "library", "donor", "condition", "folder"]].to_csv(
        root / "controls.tsv", sep="\t", index=False)
    print("PASS external controls", len(manifest), "of", len(qc), "libraries")


if __name__ == "__main__":
    main()
