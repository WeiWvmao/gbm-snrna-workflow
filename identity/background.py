"""Generate auxiliary evidence on common gene windows, keeping libraries separate."""
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse


def read(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False, dtype=str)


def symbols(folder):
    genes = pd.Index(read(folder / "genes.tsv").symbol)
    if not genes.is_unique or "" in genes:
        raise ValueError(f"Ambiguous symbols in {folder}")
    return genes


def pack(v):
    if len(v) != 22 or not np.isfinite(v).all():
        raise ValueError("Missing or non-finite chromosome estimates")
    return ",".join(map(str, v))


def summarize(x, chrom, reducer=np.mean):
    return np.stack([reducer(x[:, chrom == j], axis=1) for j in range(1, 23)], axis=1)


def windows(x, genes, panel, totals, ref):
    """Uniform transformation on shared genes, centering within each library."""
    if (x.shape != (len(ref), len(genes)) or not ref.any() or not np.isfinite(totals).all()
            or (totals <= 0).any() or not np.isfinite(x.data).all() or (x.data < 0).any()):
        raise ValueError("Check matrix axes, totals and references")
    idx = genes.get_indexer(panel.symbol)
    if min(idx) < 0:
        raise ValueError("Missing panel features")
    u = x[:, idx].toarray().astype("f", copy=False)
    u *= (1e5 / totals[:, None]).astype("f")
    np.log2(1 + u, out=u)
    u -= u.mean(0, dtype="d").astype("f")
    np.clip(u, -3, 3, out=u)
    np.exp2(u, out=u)
    blocks = panel.groupby(["chr", "bin"], sort=False).indices.values()
    y = np.stack([np.log2(u[:, b].mean(1)) for b in blocks], axis=1)
    y -= np.median(y, axis=1)[:, None]
    return y - y[ref].mean(0)


def axes(query, external):
    g = read("work/hg38.tsv").rename(columns={"chromosome_name": "chr"})
    g = g[g.chr.isin(map(str, range(1, 23)))].drop_duplicates("symbol", keep=False).copy()
    g["chr"] = g.chr.astype(int)
    g["bin"] = (pd.to_numeric(g.start_position).astype(int) - 1) // 20_000_000
    freq = Counter()
    for d in query:
        freq.update(set(read(d / "used.tsv").symbol))
    cohort = set.intersection(*(set(symbols(d)) for d in query))
    common = cohort.intersection(*(set(symbols(d)) for d in external))
    keep = g.symbol.map(freq).fillna(0).ge(len(query) / 2) & ~g.symbol.str.startswith("HLA-")
    p = g[keep & g.symbol.isin(common)].copy()
    p = p[p.groupby(["chr", "bin"]).symbol.transform("size") >= 12]
    p = p.sort_values(["chr", "bin", "symbol"]).reset_index(drop=True)
    if p.empty or p.groupby(["chr", "bin"]).size().min() < 12:
        raise ValueError("Too few shared genes per control window")
    if set(p.chr) != set(range(1, 23)):
        raise ValueError("Common panel must cover all autosomes")
    return p, g[~g.symbol.isin(freq) & g.symbol.isin(cohort)].copy()


def controls(manifest, panel, chrom, out):
    means, parts = [], []
    for row in manifest.itertuples():
        d = Path(row.folder)
        meta = read(d / "cells.tsv")
        if meta.cell_id.duplicated().any() or not {"MG", "EC"} <= set(meta.kind):
            raise ValueError(f"Check IDs and MG / EC for {row.library}")
        x = sparse.load_npz(d / "counts.npz").tocsr()
        y = windows(x, symbols(d), panel, meta.umi.to_numpy(float), meta.kind.eq("MG").to_numpy())
        for kind in ("AS", "OPC"):
            z = y[meta.kind.eq(kind).to_numpy()]
            if len(z) < 20:
                continue
            means.append([row.source, row.condition, row.donor, kind, *z.mean(0)])
            parts.extend((row.source, row.donor, kind, pack(v)) for v in summarize(z, chrom))
    if {p[2] for p in parts} != {"AS", "OPC"}:
        raise ValueError("Both AS and OPC controls are required")
    pd.DataFrame(parts, columns=["source", "donor", "kind", "y"]).to_csv(
        out / "controls.tsv", sep="\t", index=False)
    background = pd.DataFrame(means).groupby([0, 1, 2, 3]).median().to_numpy()
    return background.min(0), background.max(0)


def run():
    out = Path("work/aux")
    ext = read("inputs/controls.tsv")
    if ext.empty or ext.duplicated(["source", "library"]).any():
        raise ValueError("Expected unique control libraries within source")
    patterns = read("work/evidence/patterns.tsv").set_index("cell_id", verify_integrity=True)
    query = [Path("work/libs") / k for k in read("inputs/libraries.tsv").library]
    panel, extra = axes(query, list(map(Path, ext.folder)))
    chrom = panel.drop_duplicates(["chr", "bin"]).chr.to_numpy()
    out.mkdir(exist_ok=False)
    panel.to_csv(out / "shared_genes.tsv", sep="\t", index=False)
    lo, hi = controls(ext, panel, chrom, out)
    groups, means = [], []
    with (out / "nuclei.tsv").open("x", encoding="utf-8") as f:
        f.write("cell_id\ty\n")
        for folder in query:
            meta = read(folder / "metadata.tsv")
            glia = meta.display.eq("Glia").to_numpy()
            ref = meta.ref.eq("MY").to_numpy()
            if not (glia.any() and ref.any()):
                raise ValueError("Both glial and myeloid cells are required")
            pat = patterns.loc[meta.cell_id]
            if not pat.library.eq(folder.name).all() or not np.array_equal(pat.pattern.ne("."), glia):
                raise ValueError("Incorrect group keys")
            genes = symbols(folder)
            x = sparse.load_npz(folder / "expression.npz").tocsr()
            x.data = np.expm1(x.data) * 100
            y = windows(x, genes, panel, np.full(len(meta), 1e6), ref)
            for key, curve in zip(meta.cell_id, summarize(y, chrom)):
                f.write(key + "\t" + pack(curve) + "\n")

            pb = x[:, genes.get_indexer(extra.symbol)]

            def avg(mask):
                return np.asarray(pb[mask].mean(0, dtype=np.float64)).ravel()

            baseline = avg(ref)
            means.append([avg(glia), baseline])
            for pattern in sorted(set(pat.pattern) - {"."}):
                idx = pat.pattern.eq(pattern).to_numpy()
                v = y[idx].mean(0)
                margin = summarize((v - np.clip(v, lo, hi))[None, :], chrom, np.median)[0]
                ratio = np.log2((avg(idx) + 5) / (baseline + 5))
                groups.append((folder.name, pattern, pack(margin), ratio))
    keep = np.mean(means, axis=0).max(0) >= 2
    other = extra.loc[keep, "chr"].to_numpy()
    if set(other) != set(range(1, 23)):
        raise ValueError("Unsmoothed genes do not cover all autosomes")
    extra.loc[keep].to_csv(out / "extra_genes.tsv", sep="\t", index=False)
    rows = []
    for lib, pattern, margin, ratio in groups:
        v = ratio[keep] - np.median(ratio[keep])
        rows.append([lib, pattern, margin, pack(summarize(v[None, :], other, np.median)[0])])
    pd.DataFrame(rows, columns=["library", "pattern", "margin", "extra"]).to_csv(
        out / "groups.tsv", sep="\t", index=False)


if __name__ == "__main__":
    run()
