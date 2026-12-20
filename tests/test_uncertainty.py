import unittest
import pandas as pd
from identity.uncertainty import summarize


def records():
    data = pd.DataFrame(dict(
        cell_id=list("abcde"), library=["L1"]*4+["L2"], identity=["Unresolved"]*4+["Malignant"],
        subtype="Unresolved", tier=["U_quality_or_review"]*3 + ["U_insufficient_or_conflicting", "M_supported"],
        ambient=[.2, .2, .1, .1, .1], native_genes=[300, 299, 301, 400, 400], conflict=False,
        marker_weak=[False, True, True, False, False], display="Glia", review=[1,1,1,0,0],
        glial_panel_review=[False, False, False, True, False]))
    return data.astype(str)


class Audit(unittest.TestCase):
    def test_partition(self):
        a = records()
        original = a.copy()
        table = summarize(a).set_index("reason")
        self.assertEqual(set(table.index), {"ambient_only", "ambient_plus_other", "other_review",
                                             "U_insufficient_or_conflicting", "M_supported"})
        self.assertEqual(table.nuclei.sum(), 5)
        self.assertEqual(table.at["ambient_only", "fraction_of_library"], .25)
        self.assertEqual(table.at["M_supported", "unresolved_subtype_only"], 1)
        self.assertEqual(table.glial_review.sum(), 1)
        pd.testing.assert_frame_equal(a, original)

    def test_corrupt_input(self):
        for key, value in [("ambient", "nan"), ("review", "0"), ("conflict", "maybe"),
                           ("cell_id", "b"), ("native_genes", "-1"), ("identity", "Malignant")]:
            a = records()
            a.loc[0, key] = value
            with self.assertRaises(ValueError):
                summarize(a)
