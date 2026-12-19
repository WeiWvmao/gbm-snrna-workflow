"""One record per nucleus. Keep conflicting identities and low-margin states explicit."""
from pathlib import Path
import hashlib

import numpy as np
import pandas as pd


def read(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False, dtype=str)


def join(a, b, keys):
    if (a.empty or len(a) != len(b) or not a.cell_id.is_unique or
            not b.cell_id.is_unique or a.cell_id.eq("").any()):
        raise ValueError("Expected one row per unique nucleus")
    out = a.merge(b, how="left", on=keys, sort=False, validate="one_to_one", indicator=True)
    if not out._merge.eq("both").all() or not out.cell_id.equals(a.cell_id.reset_index(drop=True)):
        raise ValueError("Unmatched nuclei or conflicting metadata")
    return out.drop(columns="_merge")


def resolve(x):
    """Require agreement on broad identity; do not use a majority vote."""
    x = x.copy()

    def num(col):
        v = pd.to_numeric(x[col], errors="raise")
        if not np.isfinite(v).all():
            raise ValueError(f"Invalid {col}")
        return v

    if (not x.binary.isin(["Malignant", "TME", "Tie"]).all() or
            not x.call.isin(["M_support", "M_possible", "Other_host", "Glial_host",
                             "Unresolved"]).all() or not num("review").isin([0, 1]).all() or
            not num("malignant_score").between(-1e-6, 1.000001).all() or
            not np.allclose(num("malignant_score") + num("host_score"), 1, atol=1e-5, rtol=0)):
        raise ValueError("Invalid identity, review or score")
    mal, host = x.binary.eq("Malignant"), x.binary.eq("TME")
    matching = ((x.middle.eq("Astrocytes") & x.family.eq("AS")) |
                (x.middle.eq("OPCs") & x.family.eq("OPC")))
    paired = mal & x.call.eq("M_support")
    supported = mal & x.call.eq("M_possible")
    other = host & x.call.eq("Other_host")
    glial = host & x.call.eq("Glial_host") & matching
    x["identity"] = "Unresolved"
    x["tier"] = "U_" + x.reason
    for mask, identity, tier in [(paired, "Malignant", "M_paired"),
                                 (supported, "Malignant", "M_supported"),
                                 (other, "Nonmalignant", "H_lineage"),
                                 (glial, "Nonmalignant", "H_glial")]:
        if (mask & (num("review").eq(1) | x.identity.ne("Unresolved"))).any():
            raise ValueError("Incompatible or duplicate assignments")
        x.loc[mask, ["identity", "tier"]] = [identity, tier]
    conflict = ((~mal & x.call.isin(["M_support", "M_possible"])) |
                (~host & x.call.isin(["Other_host", "Glial_host"])))
    x.loc[conflict, "tier"] = "U_identity_conflict"
    x.loc[host & x.call.eq("Glial_host") & ~matching, "tier"] = "U_family_conflict"
    x["broad"] = x.middle.where(other | glial, "Unresolved").mask(paired | supported, "Malignant")
    x["subtype_candidate"] = x.m9.where(mal, x.fine)
    x["margin"] = pd.to_numeric(x.m9_margin.where(mal, x.fine_margin), errors="coerce")
    x["close"] = x.margin.lt(.10) | x.margin.isna()
    mural = x.fine.str.startswith(("Pericytes", "VLMC", "SMC", "Vascular smooth"))
    x["fine_conflict"] = x.broad.eq("Vascular-associated") & (
        (x.fine.str.startswith("Endothelial") & x.m1.isin(["Peri", "SMC", "Fib"])) |
        (mural & x.m1.eq("EC")))
    ok = (x.identity.ne("Unresolved") & ~x.close & ~x.fine_conflict &
          ~x.subtype_candidate.str.contains("Ambiguous|Undefined", case=False) &
          x.subtype_candidate.ne(""))
    x["subtype"] = x.subtype_candidate.where(ok, "Unresolved")
    # A pair of low counts may veto a non-malignant glial call. Flag for audit.
    hits = num("AS_det").where(x.family.eq("AS"), num("OPC_det"))
    quiet = num("Cycle_det").lt(2) & num("Mitotic_det").lt(2) & num("Replication_det").lt(2)
    x["glial_panel_review"] = (x.tier.eq("U_insufficient_or_conflicting") & host & matching &
                               hits.ge(3) & num("local_events").eq(0) & num("cross_multi").eq(0) &
                               num("best_score").lt(num("q95")) & quiet & num("RTK_det").ge(2))
    x["expr_only"] = (x.identity.eq("Unresolved") & num("review").eq(0) &
                      x.call.eq("Unresolved") & ~x.reason.isin(["mixed_lineage", "paired_conflict"]) &
                      num("malignant_score").ge(.8) & x.m_display.eq("Glia"))
    if (x.loc[x.ref.ne("-"), "identity"].eq("Malignant").any() or
            not x.loc[paired, "passed_events"].str.contains(",").all() or
            (num("best_score")[paired] + 1e-10 < num("q95")[paired]).any() or x.broad.eq("").any()):
        raise ValueError("Final identity checks failed")
    return x


def run(root=Path("work")):
    out = root / "annotation.tsv"
    if out.exists():
        raise FileExistsError(out)
    info = read(root / "cells.tsv")
    anchors = ["cell_id", "library", "donor", "region", "cluster"]
    x = join(info[anchors + ["coarse", "umap_1", "umap_2"]], read(root / "preliminary.tsv.gz"), anchors)
    calls = read(root / "calls.tsv").rename(columns={"id": "cell_id"})
    x = join(x, calls, ["cell_id", "library", "display"])
    x = join(x, read(root / "evidence/patterns.tsv"), ["cell_id", "library"])
    refs = pd.concat([read(root / "libs" / lib / "metadata.tsv")[["cell_id", "library", "ref"]]
                      for lib in x.library.unique()], ignore_index=True)
    x = join(x, refs, ["cell_id", "library"])
    pairs = info[["library", "donor", "region"]].drop_duplicates()
    if (pairs.library.duplicated().any() or pairs.duplicated(["donor", "region"]).any() or
            not pairs.groupby("donor").size().eq(2).all() or not pairs.region.isin(["P", "T"]).all()):
        raise ValueError("Expected a single paired library per donor and region")
    idx = pairs.set_index("library")
    if (not x.matched_library.map(idx.donor).eq(x.donor).all() or
            not x.matched_library.map(idx.region).eq(x.region.map({"T":"P", "P":"T"})).all()):
        raise ValueError("Wrong opposite-region template")
    x = resolve(x)
    x["barcode"] = x.cell_id.str.partition("|")[2]
    if x.barcode.eq("").any() or not x.cell_id.eq(x.library + "|" + x.barcode).all():
        raise ValueError("Expected library|barcode IDs")
    first = "cell_id library barcode donor region identity tier broad subtype glial_panel_review".split()
    x[first + [col for col in x if col not in first]].to_csv(out, sep="\t", index=False, mode="x")
    counts = pd.crosstab(x.library, x.identity)
    counts.to_csv(root / "by_library.tsv", sep="\t", mode="x")
    x.groupby(["library", "tier", "glial_panel_review"]).size().rename("n").to_csv(
        root / "by_evidence.tsv", sep="\t", mode="x")
    digest = hashlib.sha256()
    with out.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            digest.update(block)
    (root / "annotation.sha256").write_text(digest.hexdigest() + "  annotation.tsv\n", encoding="ascii")
    print(counts.to_string())


if __name__ == "__main__":
    run()
