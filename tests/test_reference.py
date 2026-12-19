"""Synthetic integration checks for reference preparation and panel alignment."""
import tempfile
import sys
import unittest
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from reference.prepare import read_reference, select_features



class Integration(unittest.TestCase):
    def setUp(self):
        d = tempfile.TemporaryDirectory(dir=Path.cwd())
        self.addCleanup(d.cleanup)
        self.d = Path(d.name)

    def test_reference(self):
        rng = np.random.default_rng(123)
        x = sparse.csr_matrix(rng.poisson(1.7, size=(800, 55)))
        filename = self.d / "toy.h5ad"
        with h5py.File(filename, "w") as f:
            group = f.create_group("X")
            group.attrs["encoding-type"] = "csr_matrix"
            group.attrs["shape"] = x.shape
            for name in ("indptr", "data", "indices"):
                group[name] = getattr(x, name)
            f["raw/var/ENSEMBL"] = np.array([f"g{i}" for i in range(55)], dtype="S")
            for name, keys, codes in [
                ("donor_id", ["A", "B"], np.repeat([0, 1], 400)),
                ("annotation_granular", ["SyntheticA", "SyntheticB"], np.arange(800) % 2),
                ("annotation_coarse", ["OPC-like", "Myeloid"], np.arange(800) % 2),
                ("cell_status", ["Malignant", "TME"], np.arange(800) % 2),
            ]:
                f["obs/" + name + "/codes"] = codes
                f["obs/" + name + "/categories"] = np.asarray(keys, dtype="S")
        m, genes, labels = read_reference(filename)
        self.assertEqual(m.shape, (28, 55))
        self.assertEqual(set(labels.lineage), {"malignant", "myeloid"})
        idx = labels.cell_id.str[3:].astype(int).to_numpy()
        np.testing.assert_array_equal(m.toarray(), x[idx].toarray())
        symbols = pd.Series(["MT-X"] + list(genes[1:]), index=genes)
        top = select_features(m, genes, symbols, n=40)
        self.assertEqual(len(top), 40)
        self.assertNotIn("g0", top.gene_id.tolist())


if __name__ == "__main__":
    unittest.main()
