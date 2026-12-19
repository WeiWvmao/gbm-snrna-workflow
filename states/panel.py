"""Convert the user-provided Nomura TableS2 to a checked Ensembl panel."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import posixpath
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

PROGRAMS = (
    "MP_2_OPC", "MP_3_CC", "MP_4_AC", "MP_5_Hypoxia", "MP_6_MES", "MP_7_NPC",
    "MP_8_GPC", "MP_9_ExN", "MP_10_Stress1", "MP_13_Cilia", "MP_14_NRGN",
    "MP_15_Stress2",
)


def extract(path):
    with ZipFile(path) as z:
        workbook = ET.fromstring(z.read("xl/workbook.xml"))
        sheet = workbook.find(".//{*}sheet[@name='TableS2']")
        if sheet is None:
            raise ValueError("Expected TableS2")
        rid = next(v for k, v in sheet.attrib.items() if k.endswith("}id"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        target = next(r.get("Target") for r in rels if r.get("Id") == rid)
        internal = posixpath.normpath(posixpath.join("xl", target)).lstrip("/")
        strings = []
        if "xl/sharedStrings.xml" in z.namelist():
            entries = ET.fromstring(z.read("xl/sharedStrings.xml"))
            strings = ["".join(s.itertext()) for s in entries.findall("{*}si")]
        table = ET.fromstring(z.read(internal))
    columns = {}
    genes = {k: [] for k in PROGRAMS}
    for row in table.findall(".//{*}row"):
        for cell in row.findall("{*}c"):
            col = re.match("[A-Z]+", cell.attrib["r"]).group()
            value = cell.findtext("{*}v", "")
            if cell.get("t") == "s":
                value = strings[int(value)]
            elif cell.get("t") == "inlineStr":
                value = "".join(cell.find("{*}is").itertext())
            value = value.strip()
            if value in genes:
                if col in columns or value in columns.values():
                    raise ValueError("Duplicate program header")
                columns[col] = value
            elif value and col in columns:
                genes[columns[col]].append(value)
    for k, items in genes.items():
        if len(items) != 50 or len(set(items)) != 50:
            raise ValueError(f"Expected 50 unique symbols in {k}, got {len(items)} rows")
    return genes


def convert(xlsx, annotations, output):
    programs = extract(xlsx)
    mapping = defaultdict(list)
    seen = set()
    with open(annotations, encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            gid = row["gene_id"]
            if not gid or gid in seen:
                raise ValueError("Expected unique nonempty gene IDs")
            seen.add(gid)
            mapping[row["symbol"]].append(gid)
    audit = Path(str(output) + ".mapping.tsv")
    if Path(output).exists() or audit.exists():
        raise FileExistsError("Use fresh output files")
    panel = []
    with audit.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("mp", "symbol", "n_matches", "feature"))
        for mp, symbols in programs.items():
            for symbol in symbols:
                ids = mapping[symbol]
                unique = ids[0] if len(ids) == 1 else ""
                writer.writerow((mp, symbol, len(ids), unique))
                if unique:
                    panel.append((mp, unique))
    if any(sum(name == k for name, _ in panel) < 20 for k in PROGRAMS):
        raise ValueError("Fewer than 20 mapped genes in a program. Inspect mapping.tsv")
    with open(output, "x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("mp", "feature"))
        writer.writerows(panel)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("xlsx", "annotations", "output"):
        parser.add_argument(arg, type=Path)
    convert(**vars(parser.parse_args()))
