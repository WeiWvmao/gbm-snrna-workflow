"""Build paired evidence tables from library profiles and non-tumour controls."""
import argparse
import random
import re
import shutil
from pathlib import Path

import igraph as ig
import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors

from verdict import DISPLAY, MARKERS

REFS = ("MY", "EC", "TNK")
CHROMS = [f"c{i}" for i in range(1, 23)]
META = ("cell_id library donor region display family review status ambient "
        "native_genes native ref").split()


def read(path, fields, index=None):
    tab = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if tab.empty or set(fields) - set(tab.columns) or tab[fields].eq("").any().any():
        raise ValueError(f"empty table, missing fields or blank values in {path}")
    return tab if index is None else tab.set_index(index, verify_integrity=True)


def align(frame, keys):
    if not keys.is_unique or len(frame) != len(keys) or len(keys.difference(frame.index)):
        raise ValueError("unmatched or duplicate keys")
    return frame.loc[keys]


def group_glia(x):
    """One library only. Neither donor pairing nor marker labels enter this graph."""
    if x.shape[0] < 31 or x.shape[1] < 25:
        raise ValueError("need at least 31 Glia nuclei and 25 windows per library")
    z = PCA(n_components=25, svd_solver="randomized", random_state=42).fit_transform(x)
    distances, idx = NearestNeighbors(n_neighbors=30, algorithm="brute").fit(z).kneighbors()
    weights = np.exp(-(distances / np.maximum(distances[:, -1:], 1e-8)) ** 2)
    m = sparse.csr_matrix((weights.ravel(), (np.repeat(np.arange(len(x)), 30), idx.ravel())),
                          shape=(len(x), len(x)))
    u = sparse.triu(m.maximum(m.T), k=1, format="coo")
    graph = ig.Graph(len(x), list(zip(u.row.tolist(), u.col.tolist())), directed=False)
    ig.set_random_number_generator(random.Random(42))
    membership = graph.community_leiden(objective_function="modularity", weights=u.data.tolist(),
                                        resolution=0.6, n_iterations=4).membership
    rank = np.argsort(-np.bincount(membership), kind="stable").argsort()
    return [f"C{i + 1:02d}" for i in rank[membership]]


def marker_counts(folder, meta, panels):
    """Use corrected fractional counts, with one threshold per nucleus."""
    matrix = sparse.load_npz(folder / "expression.npz").tocsr()
    genes = pd.Index(read(folder / "genes.tsv", ["symbol"]).symbol)
    if matrix.shape != (len(meta), len(genes)) or not genes.is_unique:
        raise ValueError("expression and axes do not agree")
    if not np.isfinite(matrix.data).all() or (matrix.data < 0).any():
        raise ValueError("invalid normalized expression")
    check = matrix.copy()
    check.data = np.expm1(check.data)
    if not np.allclose(check.sum(axis=1), 1e4, rtol=1e-4):
        raise ValueError("expression.npz must contain log1p(CP10K) for all genes")
    del check
    native = meta.native.to_numpy(float)
    if not np.isfinite(native).all() or np.any(native <= 0):
        raise ValueError("invalid corrected totals")
    threshold = np.log1p(5000 / native)[:, None]
    for name in MARKERS:
        keys = [name]
        if name in ("MY", "EC", "NEU", "OL", "OPC", "AS"):
            keys.append("check_" + name)
        if name == "TNK":
            keys = ["check_TNK"]
        if set(keys) - set(panels.module):
            raise ValueError(f"missing marker panel in {keys}")
        symbols = panels.loc[panels.module.isin(keys), "gene"].unique()
        idx = genes.get_indexer(symbols)
        if (idx < 0).any():
            raise ValueError(f"missing panel genes for {name}: {symbols[idx < 0].tolist()}")
        meta[name + "_det"] = (matrix[:, idx].toarray() >= threshold).sum(axis=1)


def good_windows(folder):
    tab = read(folder / "windows.tsv", ["bin", "n_genes"], "bin")
    return {k for k in tab.index[tab.n_genes.astype(int) >= 3] if re.fullmatch(r"\d+_\d+", k)}


def ordered(keys):
    return sorted(keys, key=lambda x: tuple(map(int, x.split("_"))))


def profiles(libdir, panel_path, out):
    """Freeze the pattern assignments before computing auxiliary contrasts."""
    folders = sorted(f for f in libdir.iterdir() if f.is_dir())
    if not folders or not all((f / "metadata.tsv").is_file() for f in folders):
        raise ValueError("expected per-library metadata.tsv files")
    by_lib = {d: good_windows(d) for d in folders}
    shared = ordered(set.intersection(*by_lib.values()))
    if {int(k.split("_")[0]) for k in shared} != set(range(1, 23)):
        raise ValueError("shared 10 Mb windows do not cover all autosomes")
    panels = read(panel_path, ["module", "gene"])
    out.mkdir(parents=True, exist_ok=False)
    cache = out / "profiles"
    cache.mkdir()
    summaries = []
    for i, folder in enumerate(folders):
        meta = read(folder / "metadata.tsv", META)[META].copy()
        if not meta.library.eq(folder.name).all() or meta.donor.nunique() != 1 or meta.region.nunique() != 1:
            raise ValueError("library, donor or region mismatch")
        if not meta.display.isin(DISPLAY).all() or not meta.region.isin(["P", "T"]).all():
            raise ValueError("invalid region or broad cell class")
        if not meta.family.isin(["AS", "OPC", "other"]).all() or not meta.status.isin(["low", "broad"]).all():
            raise ValueError("invalid family or status")
        meta.review = meta.review.str.upper().replace({"TRUE": "1", "FALSE": "0"})
        if not meta.review.isin(["0", "1"]).all():
            raise ValueError("review must be binary")
        marker_counts(folder, meta, panels)
        values = {}
        for ref in REFS:
            fields = ["cell_id", *CHROMS]
            if ref == "MY":
                fields.extend(ordered(by_lib[folder]))
            z = align(read(folder / (ref + ".tsv"), fields, "cell_id"), pd.Index(meta.cell_id))
            z = z[fields[1:]].astype(float)
            if not np.isfinite(z.to_numpy()).all():
                raise ValueError(f"invalid {ref} signal")
            values[ref.lower()] = z[CHROMS].to_numpy()
            if ref == "MY":
                glia = meta.display.eq("Glia").to_numpy()
                meta["pattern"] = "."
                meta.loc[glia, "pattern"] = group_glia(z.loc[glia, ordered(by_lib[folder])].to_numpy("f"))
                values["windows"] = z[shared].to_numpy()
        # Bind row and window order to the matrices so a stale cache cannot silently reorder nuclei.
        np.savez(cache / f"{i}.npz", ids=meta.cell_id.to_numpy(str), bins=np.array(shared), **values)
        meta.to_csv(cache / f"{i}.tsv", sep="\t", index=False)
        summaries.append(meta[["cell_id", "library", "pattern"]])
    assignments = pd.concat(summaries, ignore_index=True)
    if not assignments.cell_id.is_unique:
        raise ValueError("cell_id must be globally unique")
    assignments.to_csv(out / "patterns.tsv", sep="\t", index=False)


def pack(values):
    return ",".join(map(str, values))


def finalize(out, aux):
    """Join the external and unsmoothed evidence after the library groups are frozen."""
    outputs = [out / f"{k}.tsv" for k in ("cells", "events", "controls")]
    if any(path.exists() for path in outputs):
        raise FileExistsError("output already exists")
    patterns = read(out / "patterns.tsv", ["cell_id", "library", "pattern"], "cell_id")
    y = align(read(aux / "nuclei.tsv", ["cell_id", "y"], "cell_id"), patterns.index)
    keys = ["library", "pattern"]
    extra = read(aux / "groups.tsv", [*keys, "margin", "extra"], keys)
    lookup = pd.MultiIndex.from_frame(patterns.loc[patterns.pattern != ".", keys].drop_duplicates())
    extra = align(extra, lookup)
    events = []
    offset = 0
    cache = out / "profiles"
    with outputs[0].open("x", encoding="utf-8", newline="") as stream:
        for i in range(patterns.library.nunique()):
            meta = read(cache / f"{i}.tsv", META + ["pattern"])
            expected = patterns.iloc[offset:offset + len(meta)]
            if (not np.array_equal(expected.index, meta.cell_id)
                    or not np.array_equal(expected[keys].to_numpy(), meta[keys].to_numpy())):
                raise ValueError("patterns and library metadata differ")
            cells = meta.drop(columns=["donor", "region", "native", "ref"]).rename(columns={"cell_id": "id"})
            cells["y"] = y.y.iloc[offset:offset + len(meta)].to_numpy()
            with np.load(cache / f"{i}.npz", allow_pickle=False) as data:
                if not np.array_equal(data["ids"], cells.id):
                    raise ValueError("profile cache order mismatch")
                names = ["w_" + k for k in data["bins"]]
                if i and names != previous:
                    raise ValueError("window order mismatch")
                previous = names
                windows = data["windows"]
                axes = {k.lower(): data[k.lower()] for k in REFS}
            for name, vals in axes.items():
                cells[name] = [pack(row) for row in vals]
            table = pd.concat([cells, pd.DataFrame(windows, columns=names)], axis=1)
            table.to_csv(stream, sep="\t", index=False, header=(i == 0))
            for label, ix in meta.groupby("pattern").indices.items():
                if label == ".":
                    continue
                lib = meta.library.iloc[0]
                info = extra.loc[(lib, label)]
                event = dict(library=lib, donor=meta.donor.iloc[0], region=meta.region.iloc[0],
                             pattern=label, n=len(ix), review_frac=meta.review.iloc[ix].astype(int).mean(),
                             margin=info.margin, extra=info.extra)
                event.update({name: pack(vals[ix].mean(0)) for name, vals in axes.items()})
                event.update(zip(names, windows[ix].mean(0)))
                events.append(event)
            offset += len(meta)
    if offset != len(patterns):
        raise ValueError("incomplete profiles")
    pd.DataFrame(events).to_csv(outputs[1], sep="\t", index=False)
    shutil.copyfile(aux / "controls.tsv", outputs[2])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for func, args in [(profiles, ["libdir", "panel_path", "out"]), (finalize, ["out", "aux"])]:
        action = commands.add_parser(func.__name__)
        for arg in args:
            action.add_argument(arg, type=Path)
    options = vars(parser.parse_args())
    {"profiles": profiles, "finalize": finalize}[options.pop("command")](**options)
