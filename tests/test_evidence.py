"""Exercise the paired evidence pipeline on synthetic profiles and expression."""
import os
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd
from scipy import sparse

IDENTITY = Path(__file__).resolve().parents[1] / "identity"
sys.path.insert(0, str(IDENTITY))
import assemble
import background
import verdict


def save(frame, path):
    frame.to_csv(path, sep="\t", index=False)


def synthetic_inputs():
    """Two opposite signatures occur in each region, with neutral reference nuclei."""
    Path("inputs").mkdir()
    Path("controls").mkdir()
    panels = pd.read_csv(IDENTITY / "panels.tsv", sep="\t")
    genes = pd.Index(panels.gene.unique())
    # Every chromosome has 16 genes for the shared window and 4 outside smoothing.
    chrom = np.repeat(np.arange(1, 23), 20)
    genes = genes.append(pd.Index([f"synthetic_{j}" for j in range(len(chrom))]))
    positions = np.r_[np.arange(16) * 1_250_000, np.arange(4) * 1_250_000 + 10]
    loci = pd.DataFrame({"symbol": genes[-len(chrom):], "chromosome_name": chrom,
                         "start_position": np.tile(positions, 22) + 1})
    Path("work").mkdir()
    save(loci, "work/hg38.tsv")
    save(pd.DataFrame({"library": ["edge", "core"]}), "inputs/libraries.tsv")
    save(pd.DataFrame([["simulation", "ctrl", "blank", "healthy", "controls"]],
                      columns=["source", "library", "donor", "condition", "folder"]),
         "inputs/controls.tsv")
    kinds = ["MG"] * 5 + ["EC"] * 5 + ["AS"] * 20 + ["OPC"] * 20
    save(pd.DataFrame({"cell_id": [f"ctrl_{i}" for i in range(len(kinds))],
                       "kind": kinds, "umi": len(genes)}), "controls/cells.tsv")
    save(pd.DataFrame({"symbol": genes}), "controls/genes.tsv")
    sparse.save_npz("controls/counts.npz", sparse.csr_matrix(np.ones((len(kinds), len(genes)))))

    rng = np.random.default_rng(7)
    truth = {}
    for library, side in (("core", "T"), ("edge", "P")):
        folder = Path("work/libs") / library
        folder.mkdir(parents=True)
        # The two glial populations exchange chromosome 2 and 5 signal directions.
        sign = np.repeat([1, -1, 0], [56, 56, 12])
        n = len(sign)
        ids = [f"{library}_{i}" for i in range(n)]
        refs = ["-"] * 112 + ["MY"] * 4 + ["EC"] * 4 + ["TNK"] * 4
        display = ["Glia"] * 112 + ["Myeloid"] * 4 + ["Vascular"] * 4 + ["Lymphoid"] * 4
        count = np.zeros((n, len(genes)))
        delta = np.zeros(22)
        delta[1], delta[4] = 1, -1
        shift = np.outer(sign, delta)
        count[:, -len(chrom):] = 10 + 6 * shift[:, chrom - 1]
        for label, module in zip(["Glia", "Myeloid", "Vascular", "Lymphoid"], ["AS", "MY", "EC", "T"]):
            markers = panels.loc[panels.module == module, "gene"].head(3)
            count[np.ix_(np.array(display) == label, genes.get_indexer(markers))] = 10
        total = count.sum(axis=1)
        sparse.save_npz(folder / "expression.npz",
                        sparse.csr_matrix(np.log1p(count * (1e4 / total[:, None]))))
        meta = pd.DataFrame(dict(cell_id=ids, library=library, donor="pair", region=side,
                                 display=display, family=np.where(sign, "AS", "other"),
                                 review=0, status="broad", ambient=0.03, native=total,
                                 native_genes=(count > 0).sum(axis=1), ref=refs))
        save(meta, folder / "metadata.tsv")
        save(pd.DataFrame({"symbol": genes}), folder / "genes.tsv")
        save(loci.loc[np.arange(len(chrom)) % 20 < 16, ["symbol"]], folder / "used.tsv")
        bins = [f"{j}_{k}" for j in range(1, 23) for k in range(2)]
        save(pd.DataFrame({"bin": bins, "n_genes": 8}), folder / "windows.tsv")
        for ref in ("MY", "EC", "TNK"):
            win = np.repeat(0.3 * shift, 2, axis=1) + rng.normal(0, 0.002, (n, len(bins)))
            z = pd.DataFrame(np.column_stack([0.3 * shift, win]),
                             columns=[f"c{i}" for i in range(1, 23)] + bins)
            z.insert(0, "cell_id", ids)
            # Deliberately vary row order to exercise identifier-based joins.
            save(z.iloc[rng.permutation(n)], folder / f"{ref}.tsv")
        labels = {1: ("M_support", "+2,-5"), -1: ("M_support", "-2,+5"), 0: ("Other_host", ".")}
        truth.update((key, labels[direction]) for key, direction in zip(ids, sign))
    return truth


class EvidenceTest(unittest.TestCase):
    def test_paired_pipeline(self):
        original = Path.cwd()
        with tempfile.TemporaryDirectory() as tmp:
            try:
                os.chdir(tmp)
                truth = synthetic_inputs()
                out = Path("work/evidence")
                assemble.profiles(Path("work/libs"), IDENTITY / "panels.tsv", out)
                background.run()
                assemble.finalize(out, Path("work/aux"))
                verdict.run(out / "cells.tsv", out / "events.tsv", out / "controls.tsv", "work/calls.tsv")
                got = pd.read_csv("work/calls.tsv", sep="\t")
                self.assertTrue(got.id.is_unique)
                self.assertEqual(set(got.id), set(truth))
                for row in got.itertuples():
                    self.assertNotEqual(row.library, row.matched_library)
                    self.assertEqual((row.call, row.passed_events), truth[row.id], row.id)
            finally:
                os.chdir(original)


if __name__ == "__main__":
    unittest.main()
