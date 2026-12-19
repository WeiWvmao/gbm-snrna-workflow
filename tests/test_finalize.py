"""Synthetic end-stage cases; no atlas or cohort files are needed."""
import unittest
import pandas as pd

from identity.finalize import join, resolve


def nucleus(**updates):
    values = dict(binary="TME", call="Unresolved", reason="insufficient_or_conflicting",
                  review=0, malignant_score=.2, host_score=.8, middle="Astrocytes",
                  family="AS", fine="Astrocyte A", m1="AS", m9="AC-progenitor-like",
                  m9_margin=.4, fine_margin=.30, AS_det=4, OPC_det=0, Cycle_det=0,
                  Mitotic_det=0, Replication_det=0, local_events=0, cross_multi=0,
                  RTK_det=2, best_score=0., q95=.1, m_display="Glia", ref="-",
                  passed_events=".")
    values.update(updates)
    return values


class Final(unittest.TestCase):
    def test_retain_ambiguous_glia(self):
        y = resolve(pd.DataFrame([nucleus(), nucleus(local_events=1), nucleus(middle="OPCs"),
                                  nucleus(call="Glial_host", RTK_det=0)]))
        self.assertEqual(y.glial_panel_review.tolist(), [True, False, False, False])
        self.assertEqual(y.identity.tolist(), ["Unresolved"] * 3 + ["Nonmalignant"])
        self.assertEqual(y.subtype.iloc[0], "Unresolved")

    def test_conflict_margin_and_vascular_check(self):
        y = resolve(pd.DataFrame([
            nucleus(call="M_support", passed_events="+2,-4"),
            nucleus(call="M_support", binary="Malignant", malignant_score=.95,
                    host_score=.05, passed_events="+2,-4", best_score=.2, m9_margin=.09),
            nucleus(call="Other_host", middle="Vascular-associated", fine="Pericytes",
                    family="other", m1="EC")]))
        self.assertEqual(y.tier.tolist(), ["U_identity_conflict", "M_paired", "H_lineage"])
        self.assertTrue(y.subtype.eq("Unresolved").all())
        self.assertTrue(y.fine_conflict.iat[2])

    def test_bad_keys(self):
        x = pd.DataFrame({"cell_id": ["a", "b"], "library": ["one", "two"]})
        self.assertEqual(join(x, x.iloc[::-1], list(x)).cell_id.tolist(), ["a", "b"])
        with self.assertRaises(ValueError):
            join(x, x.assign(library="one"), list(x))
        with self.assertRaises(ValueError):
            join(x, x.assign(cell_id="a"), list(x))


if __name__ == "__main__":
    unittest.main()
