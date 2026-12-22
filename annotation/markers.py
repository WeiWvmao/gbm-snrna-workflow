"""Calculate per-nucleus marker evidence from preprocessed expression only."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse


def table(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def panels(path):
    # Keep the exact same gene sets for the independent marker measurements
    # and the detection counts entering the final identity decision.
    data = table(path)
    if data[["module", "gene"]].eq("").any().any() or data.duplicated().any():
        raise ValueError("Missing or duplicate marker")
    data["module"] = data.module.str.replace("^check_", "", regex=True)
    return data.groupby("module", sort=False).gene.unique().to_dict()


PANEL = panels(Path(__file__).resolve().parents[1] / "identity" / "panels.tsv")
# Activity markers such as MES, RTK, React and Cycle are recorded separately.
# Giving them lineage votes would reclassify reactive or cycling host cells.
BROAD = {"Myeloid": ["MY"], "Vascular": ["EC", "Peri", "SMC", "Fib"],
         "Lymphoid": ["T", "NK", "TNK", "B"], "Neuron": ["NEU"],
         "Oligo": ["OL"], "Glia": ["AS", "OPC", "GP", "NPC"]}
LINEAGES = {panel: name for name, panels in BROAD.items() for panel in panels}
KEYS = "cell_id library donor region cluster".split()



def read_library(folder):
    cells, genes = table(folder / "cells.tsv"), table(folder / "genes.tsv")
    if (cells.empty or cells[KEYS].eq("").any().any() or cells.cell_id.duplicated().any()
            or not cells.library.eq(folder.name).all() or cells.donor.nunique() != 1
            or cells.region.nunique() != 1 or not cells.region.isin(["T", "P"]).all()
            or genes.symbol.duplicated().any() or genes.symbol.eq("").any()):
        raise ValueError(f"Invalid library, region or feature keys in {folder}")
    cells = cells[KEYS + "native native_genes ambient umi genes mt_pct doublet_score".split()].copy()
    for col in cells.columns[len(KEYS):]:
        cells[col] = pd.to_numeric(cells[col])
        if not np.isfinite(cells[col]).all():
            raise ValueError(f"Non-finite {col} in {folder}")
    if cells.native.min() <= 0:
        raise ValueError("Nonpositive corrected totals")

    symbols = pd.Index(genes.symbol)
    lookup = sorted({g for panel in PANEL.values() for g in panel})
    missing = sorted(set(lookup) - set(symbols))
    print(f"{folder.name} missing markers: {','.join(missing) or 'none'}", flush=True)
    if missing:
        raise ValueError(f"Missing markers in {folder.name}: {missing}")
    found = [g for g in lookup if g not in missing]
    x = sparse.load_npz(folder / "expression.npz")
    if x.format != "csr" or x.shape != (len(cells), len(genes)):
        raise ValueError(f"Expected cells by genes CSR for {folder}")
    # Chunked total check avoids allocating a second whole matrix.
    for lo in range(0, len(cells), 512):
        y = x[lo:lo+512].astype("float64", copy=True)
        if y.data.size and (not np.isfinite(y.data).all() or y.data.min() < 0):
            raise ValueError(f"Invalid expression in {folder}")
        np.expm1(y.data, out=y.data)
        if not np.allclose(np.asarray(y.sum(axis=1)).ravel(), 1e4, rtol=1e-4):
            raise ValueError(f"Expected log1p(CP10K) for {folder}")
    values = x[:, symbols.get_indexer(found)].toarray()
    return cells, pd.Index(found), values


def measurements(cells, genes, values):
    detected = values >= np.log1p(5000.0 / cells.native.to_numpy())[:, None]
    counts, scores = {}, {}
    for k, panel in PANEL.items():
        idx = genes.get_indexer(panel)
        available = idx[idx >= 0]
        if len(available) < 2:
            raise ValueError(f"Insufficient marker coverage for {k}")
        counts[k] = detected[:, available].sum(1)
        # Drop the strongest gene within each panel for the ranking. A very
        # abundant single transcript cannot by itself decide the winning lineage.
        expr = values[:, available] * detected[:, available]
        scores[k] = (expr.sum(axis=1, dtype=float) - expr.max(1)) / (len(available) - 1)

    s = pd.DataFrame(scores)
    hits = pd.DataFrame(counts)
    a = s[list(LINEAGES)]
    order = np.argsort(-a.to_numpy(), axis=1, kind="stable")[:, :2]
    first, second = a.columns.to_numpy()[order].T
    s1, s2 = np.take_along_axis(a.to_numpy(), order, axis=1).T
    disp = pd.Series(first).map(LINEAGES)
    lanes = pd.DataFrame({k: s[g].max(axis=1) for k, g in BROAD.items()})
    remain = lanes.mask(np.equal.outer(disp.to_numpy(), lanes.columns.to_numpy()), -1)
    rival, other = remain.idxmax(axis=1), remain.max(axis=1)
    # Flags for review, never a switch to the majority lineage of the cluster.
    sparse_panel = s1 <= 0
    mixed = (other > 0) & (other >= .5 * s1)
    tie = (s1 == s2) & ~sparse_panel
    lineage_tie = (s1 == other) & ~sparse_panel
    # The correction fraction is descriptive only.
    poor = cells.native_genes < 300
    info = pd.DataFrame({
        "m1": np.where(sparse_panel, "-", first), "strength": s1,
        "m2": np.where(s2 > 0, second, "-"), "strength2": s2,
        "m_display": disp.mask(sparse_panel | lineage_tie, "Review"),
        "m_family": np.where(np.isin(first, ["AS", "OPC"]) & ~sparse_panel & ~tie, first, "other"),
        "m_other": rival.mask(other <= 0, "-"), "m_other_score": other,
        "m_mixed": mixed.astype(int), "m_sparse": sparse_panel.astype(int),
        "m_tie": tie.astype(int), "m_low": poor.astype(int),
    })
    return pd.concat([cells, info, hits.add_suffix("_det"), s.add_suffix("_score")], axis=1)
