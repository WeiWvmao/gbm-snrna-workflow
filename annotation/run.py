"""Run one GBM-space projection, independent markers and a single mixed-group review."""
from pathlib import Path
import random
import subprocess

import anndata as ad
import igraph as ig
import numpy as np
import pandas as pd
from scipy import sparse

if __package__:
    from . import audit, markers
else:
    import audit
    import markers


HOST = {"Astrocytes": "Glia", "OPCs": "Glia", "Oligodendrocytes": "Oligo",
        "Neurons (Exc)": "Neuron", "Neurons (Inh)": "Neuron", "Lymphocytes": "Lymphoid",
        "Myeloid": "Myeloid", "Vascular-associated": "Vascular"}


def save(frame, path):
    frame.to_csv(path, sep="\t", index=False, mode="x")


def load_evidence(root, out, cells, libraries):
    """Validate the input axes, then align both streams to the expression graph."""
    quality = "native native_genes ambient umi genes mt_pct doublet_score".split()
    rows, coverage = [], []
    query_genes = markers.table(root / "query_genes.tsv")
    for lib in libraries:
        folder = root / "libs" / lib
        info, genes, values = markers.read_library(folder)
        if not markers.table(folder / "genes.tsv").equals(query_genes):
            raise ValueError(f"Gene axis changed in {lib}")
        original = cells.loc[cells.library == lib, markers.KEYS].reset_index(drop=True)
        if not original.equals(info[markers.KEYS]):
            raise ValueError(f"Library and graph IDs disagree in {lib}")
        for panel, names in markers.PANEL.items():
            coverage.append((lib, panel, len(names), int(genes.isin(names).sum())))
        scores = markers.measurements(info, genes, values)
        atlas = markers.table(out / "atlas" / (lib + ".atlas.tsv.gz"))
        if not atlas.cell_id.equals(info.cell_id) or not atlas.library.eq(lib).all():
            raise ValueError(f"Atlas and expression IDs disagree in {lib}")
        for col in ["malignant_score", "host_score", "binary_margin", "fine_margin", "m9_margin"]:
            atlas[col] = pd.to_numeric(atlas[col])
        rows.append(pd.concat([scores, atlas.drop(columns=["cell_id", "library"])], axis=1))
    save(pd.DataFrame(coverage, columns=["library", "module", "total", "found"]),
         out / "marker_coverage.tsv")
    x = pd.concat(rows, ignore_index=True)
    if not x.cell_id.equals(cells.cell_id) or not x.columns.is_unique:
        raise ValueError("Expected cells grouped by library in graph order")
    if not np.allclose(x[quality].to_numpy(float), cells[quality].to_numpy(float), atol=1e-7):
        raise ValueError("Library and global QC measurements differ")
    return x


def review(x):
    """Assign expression flags and candidate reference families, independently of CNA."""
    x["atlas_display"] = x.middle.map(HOST).fillna("Review").mask(x.binary.eq("Malignant"), "Glia")
    x["display"] = x.atlas_display
    x["family"] = x.m_family
    x["consensus_lineage"] = x.display.eq(x.m_display)
    x["linked_marker_n"], x["linked_marker_score"] = 0, 0.0
    for label, panels in markers.BROAD.items():
        keep = x.display.eq(label)
        x.loc[keep, "linked_marker_n"] = x.loc[keep, [k + "_det" for k in panels]].max(axis=1)
        x.loc[keep, "linked_marker_score"] = x.loc[keep, [k + "_score" for k in panels]].max(axis=1)
    rival = x.m_display.ne("Review") & ~x.consensus_lineage & x.strength.gt(0)
    x["conflict"] = rival & x.linked_marker_score.lt(.5 * x.strength)
    host = ~x.display.isin(["Review", "Glia"])
    x["marker_weak"] = host & ~x.consensus_lineage & x.linked_marker_n.lt(2)
    x["status"] = np.where(x.m_low.eq(1), "low", "broad")
    x["review"] = (x.m_low.eq(1) | x.display.eq("Review") | x.conflict | x.marker_weak).astype(int)
    # Core marker competition and cycling exclusion are applied in preprocess/cna.R.
    candidates = x.display.map({"Myeloid": "MY", "Vascular": "EC", "Lymphoid": "TNK"})
    best = x.m1.replace({"T": "TNK", "NK": "TNK"})
    x["candidate"] = candidates.where(candidates.eq(best), "-")
    x["ref_clean"] = x.candidate.ne("-") & x.review.eq(0)
    return x


def summarize(x, field):
    def best(values):
        terms = values.value_counts().head(3)
        return "/".join(f"{k} {100 * n / len(values):.0f}" for k, n in terms.items())

    groups = x.groupby(field)
    tab = groups.agg(n=("cell_id", "size"), donors=("donor", "nunique"),
                     library=("library", best), genes=("native_genes", "median"),
                     ambient=("ambient", "median"), low=("m_low", "mean"),
                     mixed=("m_mixed", "mean"), atlas=("atlas_display", best),
                     marker=("m_display", best), transfer_top=("middle", best), m1=("m1", best),
                     mal_score=("malignant_score", "median"), support=("consensus_lineage", "mean"),
                     review=("review", "mean"))
    tab["mal_pct"] = x.binary.eq("Malignant").groupby(x[field]).mean()
    return tab.round(4)


def refine(x, adj, groups):
    """One pass on the induced expression graph. Membership is only for reporting."""
    x["sub"] = x.cluster.copy()
    groups["trigger"] = "-"
    for label, i in x.groupby("cluster").indices.items():
        row, part = groups.loc[label], x.iloc[i]
        if len(i) < 100:
            continue
        why, a = [], part.atlas_display.value_counts(normalize=True)
        if len(a) > 1 and a.iloc[1] >= .10:
            why.append("lineage")
        if min(part.binary.eq(k).mean() for k in ("Malignant", "TME")) >= .10:
            why.append("identity")
        if row.mixed >= .25 or row.support < .60:
            why.append("marker")
        if row.low >= .10 or row.genes < 900:
            why.append("quality")
        if not why:
            continue
        edges = sparse.triu(adj[i][:, i], 1, format="coo")
        if not edges.nnz:
            why.append("no_internal_edges")
        else:
            graph = ig.Graph(len(i), list(zip(edges.row.tolist(), edges.col.tolist())), directed=False)
            ig.set_random_number_generator(random.Random(42))
            membership = graph.community_leiden(objective_function="modularity", weights=edges.data.tolist(),
                                                resolution=.45, n_iterations=4).membership
            sizes = np.bincount(membership)
            rank = np.argsort(-sizes, kind="stable").argsort()
            x.loc[i, "sub"] = [label + (f".{rank[k] + 1:02d}" if sizes[k] >= 25 else ".small")
                               for k in membership]
        groups.at[label, "trigger"] = "|".join(why)


def contrasts(root, x, field):
    """Rank genes by descriptive expression difference and report detection fractions."""
    symbols = markers.table(root / "query_genes.tsv").symbol
    codes, levels = pd.factorize(x[field], sort=True)
    n = np.bincount(codes)
    if len(n) < 2:
        raise ValueError("Need at least two expression groups for contrasts")
    sums, squares, detected = np.zeros((3, len(n), len(symbols)), dtype=float)
    for lib, i in x.groupby("library", sort=False).indices.items():
        folder = root / "libs" / lib
        a = sparse.load_npz(folder / "expression.npz")
        limits = np.log1p(5000. / x.native.to_numpy()[i])
        for start in range(0, len(i), 500):
            end = min(start + 500, len(i))
            block = a[start:end]
            labels = codes[i[start:end]]
            one = sparse.csr_matrix((np.ones(len(labels)), (labels, np.arange(len(labels)))),
                                    shape=(len(n), len(labels)))
            sums += (one @ block).toarray()
            squares += (one @ block.power(2)).toarray()
            threshold = np.repeat(limits[start:end], np.diff(block.indptr))
            block.data = (block.data >= threshold).astype(np.float32)
            detected += (one @ block).toarray()
    a, b = n[:, None], len(x) - n[:, None]
    mu, rest = sums / a, (sums.sum(0) - sums) / b
    se = np.sqrt(np.maximum(0, squares / a - mu**2) / a +
                 np.maximum(0, (squares.sum(0) - squares) / b - rest**2) / b + 1e-12)
    score, frac, other = (mu - rest) / se, detected / a, (detected.sum(0) - detected) / b
    eligible = ~symbols.str.startswith(("MT-", "RPS", "RPL")).to_numpy()
    rows = []
    for j, label in enumerate(levels):
        idx = np.flatnonzero(eligible & (frac[j] >= .05) & (score[j] > 0))
        top = idx[np.argsort(-score[j, idx], kind="stable")[:40]]
        for rank, k in enumerate(top, 1):
            rows.append((label, n[j], rank, symbols.iat[k], mu[j, k], rest[j, k],
                         frac[j, k], other[j, k], score[j, k]))
    return pd.DataFrame(rows, columns=[field, "n", "rank", "gene", "mean", "rest", "pct",
                                       "rest_pct", "rank_stat"])


def run(root=Path("work")):
    out = root / "annotation"
    if out.exists() or (root / "review.tsv").exists() or (root / "preliminary.tsv.gz").exists():
        raise FileExistsError("Use a fresh preprocessing directory")
    cells = markers.table(root / "cells.tsv")
    if not cells.cell_id.is_unique or not cells.library.str.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*").all():
        raise ValueError("Duplicate cell IDs or invalid library names")
    libraries = cells.library.unique().tolist()
    # Give R a relative work path even on hosts with a non-ASCII parent folder.
    script = Path(__file__).resolve().with_name("transfer.R")
    subprocess.run(["Rscript", "--vanilla", str(script), "."], cwd=root, check=True)
    audit.audit(root / "ref", out / "atlas", libraries, root / "cells.tsv")
    x = review(load_evidence(root, out, cells, libraries))
    graph = ad.read_h5ad(root / "graph.h5ad")
    if not np.array_equal(graph.obs_names, x.cell_id):
        raise ValueError("Graph and matrix axes differ")
    groups = summarize(x, "cluster")
    refine(x, graph.obsp["connectivities"].tocsr(), groups)
    del graph
    for name, tab in [("cluster", groups), ("sub", summarize(x, "sub"))]:
        top = contrasts(root, x, name)
        save(top, out / (name + "_genes.tsv"))
        tab["genes_top"] = top[top["rank"] <= 10].groupby(name).gene.agg(",".join)
        save(tab.reset_index(), out / (name + "_review.tsv"))
    save(pd.crosstab(x.atlas_display, x.m_display).reset_index(), out / "atlas_marker.tsv")
    report = x.groupby(["library", "display"]).agg(
        n=("cell_id", "size"), review=("review", "sum"), low=("m_low", "sum"),
        ref_candidate=("ref_clean", "sum"), weak=("marker_weak", "sum"),
        conflict=("conflict", "sum"), agree=("consensus_lineage", "mean"))
    save(report.reset_index(), out / "expression_audit.tsv")
    save(x, root / "preliminary.tsv.gz")
    save(x["cell_id display candidate family status review".split()], root / "review.tsv")
    print(f"Reviewed {len(x)} nuclei, {len(groups)} expression groups, {x['sub'].nunique()} review groups")


if __name__ == "__main__":
    run()
