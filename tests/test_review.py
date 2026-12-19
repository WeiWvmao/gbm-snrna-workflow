"""Check the two manual review tables and key-based routing on synthetic nuclei."""
import csv
import os
from pathlib import Path
import tempfile
import unittest

import workflow


class ManualReview(unittest.TestCase):
    def test_review_and_gates(self):
        old = Path.cwd()
        with tempfile.TemporaryDirectory() as tmp:
            try:
                os.chdir(tmp)
                Path("inputs").mkdir()
                Path("work").mkdir()

                def write(path, names, records):
                    with open(path, "w", encoding="utf-8", newline="") as f:
                        out = csv.writer(f, delimiter="\t")
                        out.writerow(names.split())
                        out.writerows(records)

                labels = ["Glia", "Glia", "Myeloid", "Review", "Oligo"]
                tiers = ["M_support", "M_possible", "Other_host", "Unresolved", "Other_host"]
                ids = [f"demo|x{i}" for i in range(len(labels))]
                write("work/cells.tsv", "cell_id library donor region cluster",
                      [[key, "demo", "pair", "T", i] for i, key in enumerate(ids)])
                write("work/subgroups.tsv", "cell_id cluster subgroup",
                      [[key, i, "not_split"] for i, key in enumerate(ids)])
                workflow.template("expression")
                workflow.template("branches")
                fields = "cluster subgroup n display candidate family status review rationale"
                review = [[i, "not_split", 1, label, "-", "other", "broad",
                           int(label == "Review"), "synthetic"] for i, label in enumerate(labels)]
                write("inputs/review.tsv", fields, review[:-1])
                with self.assertRaises(ValueError):
                    workflow.expand_review()
                write("inputs/review.tsv", fields, review[::-1])
                workflow.expand_review()
                write("work/calls.tsv", "id library display call",
                      [[ids[i], "demo", labels[i], tiers[i]] for i in reversed(range(len(ids)))])
                workflow.make_gates()
                result = list(workflow.rows("work/gates.tsv"))
                self.assertEqual([r["cell_id"] for r in result], ids)
                self.assertEqual([r["tier"] for r in result], tiers)
                self.assertEqual([r["lineage"] for r in result],
                                 ["malignant", "malignant", "myeloid", "undetermined", "other"])
            finally:
                os.chdir(old)


if __name__ == "__main__":
    unittest.main()
