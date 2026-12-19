"""Small invented inputs exercise decision order and paired-template constraints."""
import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "identity"))
import verdict


def signal(*events):
    return [0.25 * ((j in events) - (-j in events)) for j in range(1, 23)]


def profile(*events):
    values = signal(*events)
    v = ",".join(map(str, values))
    windows = {f"w_{i}_0": x for i, x in enumerate(values, 1)}
    return dict(my=v, ec=v, tnk=v, **windows)


def group(side, label, *events):
    p = profile(*events)
    return dict(library="toy_" + side, donor="toy", region=side, pattern=label,
                n=60, review_frac=0, margin=p["my"], extra=p["my"], **p)


def cell(name, pattern, *events, **extra):
    p = profile(*events)
    counts = {k + "_det": 0 for k in verdict.MARKERS}
    counts["AS_det"] = 3
    row = dict(id=name, library="toy_P", display="Glia", family="AS", pattern=pattern,
               review=0, status="broad", ambient=0.03, native_genes=800,
               y=p["my"], **p, **counts)
    row.update(extra)
    return row


def fixtures():
    events = [group("P", "wide", 2, -5), group("P", "quiet"),
              group("T", "both", 2, -5), group("T", "first", 2), group("T", "second", -5)]
    cells = [cell("both", "wide", 2, -5),
             cell("one", "wide", 2, MES_det=3),
             cell("host", "quiet", -2, 5),
             cell("immune", ".", display="Myeloid", family="other", MY_det=2, AS_det=0),
             cell("quality", "wide", 2, -5, ambient=0.2),
             cell("mixed", "wide", 2, -5, EC_det=4),
             cell("conflict", ".", 2, -5, display="Myeloid", family="other", MY_det=3),
             cell("sparse", "wide", 2, -5, AS_det=0),
             cell("review", "quiet", review=1)]
    controls = [dict(source="synthetic", donor="blank", kind=k, y=profile()["my"])
                for k in ("AS", "OPC")]
    return cells, events, controls


def write_inputs(folder, tables):
    paths = []
    for name, table in zip(("cells", "events", "controls"), tables):
        path = folder / (name + ".tsv")
        with path.open("x", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=table[0], delimiter="\t")
            writer.writeheader()
            writer.writerows(table)
        paths.append(path)
    return paths


class R1(unittest.TestCase):
    def evaluate(self, tables):
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
            output = Path(tmp) / "out.tsv"
            verdict.run(*write_inputs(Path(tmp), tables), output)
            with output.open(encoding="utf-8", newline="") as f:
                return list(csv.DictReader(f, delimiter="\t"))

    def test_order(self):
        results = self.evaluate(fixtures())
        self.assertEqual([r["call"] for r in results], [
            "M_support", "M_possible", "Glial_host", "Other_host",
            "Unresolved", "Unresolved", "Unresolved", "Unresolved", "Unresolved"])
        self.assertEqual(results[0]["passed_events"], "+2,-5")

    def test_no_pooling_of_templates(self):
        tables = fixtures()
        tables[1][2]["n"] = 49
        hit = self.evaluate(tables)[0]
        self.assertEqual((hit["call"], hit["shared_hits"]), ("M_possible", "1"))

    def test_neutral_windows_do_not_support_loss(self):
        tables = fixtures()
        for key in list(tables[0][0]):
            if key.startswith("w_5_"):
                tables[0][0][key] = 0
        hit = self.evaluate(tables)[0]
        self.assertEqual((hit["own_hits"], hit["local_events"]), ("1", "2"))
        self.assertNotEqual(hit["call"], "M_support")

    def test_non_tumor_background(self):
        tables = fixtures()
        tables[1][0]["margin"] = profile(2)["my"]
        self.assertEqual(self.evaluate(tables)[0]["call"], "Unresolved")

    def test_no_cross_donor_pair(self):
        tables = fixtures()
        for row in tables[1]:
            if row["region"] == "T":
                row["donor"] = "another"
        with self.assertRaises(ValueError):
            self.evaluate(tables)

    def test_weight_per_donor(self):
        self.assertAlmostEqual(verdict.q95([(0, "one")] * 20 + [(1, "two")]), 0.9)


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--example":
        folder = Path(sys.argv[2])
        folder.mkdir(parents=True, exist_ok=False)
        write_inputs(folder, fixtures())
    else:
        unittest.main()
