"""Test marker and review invariants on synthetic expression and graph inputs."""
import unittest

import numpy as np
import pandas as pd
from scipy import sparse

from annotation import markers, run


def make_data(cases, ambient=0.):
    symbols = pd.Index(sorted({gene for panel in markers.PANEL.values() for gene in panel}))
    x = np.zeros((len(cases), len(symbols)))
    atlas, role = [], []
    for i, (name, label) in enumerate(cases):
        hits = markers.PANEL[name] if name in markers.PANEL else [name]
        x[i, symbols.get_indexer(hits)] = 2
        atlas.append(label)
        role.append("Malignant" if label == "OPC-like" else "TME")
    cells = pd.DataFrame(dict(cell_id=[f"cell{i}" for i in range(len(cases))],
                              native=1000, ambient=ambient, native_genes=500, middle=atlas,
                              binary=role, cluster="mixed", donor="donor", library="example",
                              malignant_score=np.array(role) == "Malignant"))
    return markers.measurements(cells, symbols, x)


class TestMarkers(unittest.TestCase):
    def test_lineage_and_candidates(self):
        x = run.review(make_data([("MY", "Myeloid"), ("T", "Lymphocytes"),
                                  ("NK", "Lymphocytes"), ("Peri", "Vascular-associated"),
                                  ("EC", "Vascular-associated"), ("B", "Lymphocytes"),
                                  ("OPC", "OPC-like"), ("AS", "Astrocytes")]))
        self.assertEqual(x.candidate.tolist(), ["MY", "TNK", "TNK", "-", "EC", "-", "-", "-"])
        self.assertEqual(x.family.iloc[-2:].tolist(), ["OPC", "AS"])
        self.assertEqual(x.review.sum(), 0)
        self.assertEqual(x.loc[0, "MY_det"], len(markers.PANEL["MY"]))

    def test_ambient_has_no_effect_on_reference_or_review(self):
        cases = [("MY", "Myeloid"), ("EC", "Vascular-associated"), ("OPC", "OPC-like")]
        baseline = run.review(make_data(cases))
        for v in (.2, .6):
            check = run.review(make_data(cases, ambient=v))
            for k in ["m_low", "review", "candidate", "ref_clean"]:
                self.assertEqual(baseline[k].tolist(), check[k].tolist())

    def test_conflicts_and_quality(self):
        x = make_data([("PTPRC", "Myeloid"), ("MY", "Astrocytes"),
                       ("MY", "Myeloid"), ("AS", "OPCs")])
        x.loc[2, "m_low"] = 1
        run.review(x)
        self.assertEqual(x.loc[0, "strength"], 0.)
        self.assertTrue(x.loc[1, "conflict"])
        self.assertFalse(x.loc[2, "ref_clean"])
        self.assertEqual(x.review.tolist(), [1, 1, 1, 0])
        self.assertEqual(x.loc[3, "family"], "AS")

    def test_reclustering_never_relabels(self):
        x = run.review(make_data([("MY", "Myeloid")] * 100 + [("OPC", "OPC-like")] * 30))
        original = x.copy()
        graph = sparse.block_diag([np.ones((n, n)) - np.eye(n) for n in (100, 30)], format="csr")
        graph.eliminate_zeros()
        groups = run.summarize(x, "cluster")
        run.refine(x, graph, groups)
        self.assertIn("identity", groups.iloc[0].trigger)
        self.assertEqual(x["sub"].nunique(), 2)
        pd.testing.assert_frame_equal(x[original.columns], original)


if __name__ == "__main__":
    unittest.main()
