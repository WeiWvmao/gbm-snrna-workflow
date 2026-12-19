"""Exercise the spreadsheet parser with a tiny XML workbook and fabricated symbols."""
import csv
from pathlib import Path
import sys
import tempfile
import unittest
from zipfile import ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from states.panel import PROGRAMS, convert


class PanelTest(unittest.TestCase):
    def test_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            strings = "".join(f"<si><t>{mp}</t></si>" for mp in PROGRAMS)
            heading = "".join(f'<c r="{chr(i+65)}1" t="s"><v>{i}</v></c>'
                              for i in range(len(PROGRAMS)))
            rows = [f"<row>{heading}</row>"]
            for k in range(50):
                cells = "".join(f'<c r="{chr(i+65)}{k+2}" t="inlineStr"><is><t>fake{k}</t></is></c>'
                                for i in range(len(PROGRAMS)))
                rows.append(f"<row>{cells}</row>")
            with ZipFile(d / "book.xlsx", "w") as z:
                z.writestr("xl/workbook.xml", '<w xmlns:r="rel"><sheet name="TableS2" r:id="x"/></w>')
                z.writestr("xl/_rels/workbook.xml.rels", '<rs><r Id="x" Target="worksheets/s.xml"/></rs>')
                z.writestr("xl/sharedStrings.xml", f"<sst>{strings}</sst>")
                z.writestr("xl/worksheets/s.xml", "<sheet>" + "".join(rows) + "</sheet>")
            text = "".join(f"id{k}\tfake{k}\n" for k in range(49))
            (d / "genes.tsv").write_text("gene_id\tsymbol\n" + text + "dup\tfake0\n", encoding="utf-8")
            convert(d / "book.xlsx", d / "genes.tsv", d / "panel.tsv")
            with (d / "panel.tsv").open(encoding="utf-8") as f:
                t = list(csv.DictReader(f, delimiter="\t"))
            self.assertEqual(len(t), 48 * len(PROGRAMS))
            self.assertFalse(any(row["feature"] in {"dup", "id0", "id49"} for row in t))


if __name__ == "__main__":
    unittest.main()
