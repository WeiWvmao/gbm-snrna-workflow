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


def good_windows(folder):
    tab = read(folder / "windows.tsv", ["bin", "n_genes"], "bin")
    return {k for k in tab.index[tab.n_genes.astype(int) >= 3] if re.fullmatch(r"\d+_\d+", k)}


def ordered(keys):
    return sorted(keys, key=lambda x: tuple(map(int, x.split("_"))))



if __name__=='__main__':
    out=[]
    for lib in pd.read_table('inputs/libraries.tsv').library:
        d=Path('work/libs')/lib
        a=pd.read_table(d/'metadata.tsv').set_index('cell_id',verify_integrity=True)
        cols=ordered(good_windows(d))
        mask=a.display=='Glia'
        v=pd.read_table(d/'MY.tsv',usecols=['cell_id']+cols).set_index('cell_id',verify_integrity=True)
        a['pattern']='.'
        a.loc[mask,'pattern']=group_glia(v.loc[a.index[mask],cols].to_numpy('f'))
        out.append(a[['library','pattern']])
    z=pd.concat(out,verify_integrity=True)
    z.to_csv('work/patterns.tsv',sep='\t',mode='x')
