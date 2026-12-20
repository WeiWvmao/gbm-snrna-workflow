"""Read-only audit of identity abstentions, with mutually exclusive reasons."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

FIELDS = "cell_id library identity subtype tier ambient native_genes conflict marker_weak display review glial_panel_review".split()


def flag(s):
    # The pipeline stores both bool flags and 0/1 integers.
    values = s.astype(str).str.lower().map({"1": True, "true": True, "0": False, "false": False})
    if values.isna().any():
        raise ValueError(f"Invalid flag in {s.name}")
    return values


def summarize(a):
    if (a.empty or a.cell_id.duplicated().any() or a[FIELDS].isna().any().any() or
            a[FIELDS].astype(str).apply(lambda s: s.str.strip().eq("")).any().any()):
        raise ValueError("Expected complete rows and unique nuclei")
    ambient = pd.to_numeric(a.ambient)
    genes = pd.to_numeric(a.native_genes)
    if (not ambient.between(0, 1).all() or not np.isfinite(genes).all() or
            not genes.ge(0).all() or not genes.mod(1).eq(0).all()):
        raise ValueError("Invalid ambient fraction or feature count")
    high = ambient.ge(.20)
    other = genes.lt(300) | a.display.eq("Review") | flag(a.conflict) | flag(a.marker_weak)
    u = a.identity.eq("Unresolved")
    review = flag(a.review)
    panel = flag(a.glial_panel_review)
    if (not a.identity.isin(["Malignant", "Nonmalignant", "Unresolved"]).all() or
            not u.eq(a.tier.str.startswith("U_")).all() or
            not review.eq(high | other).all() or not review.eq(a.tier.eq("U_quality_or_review")).all() or
            (panel & ~a.tier.eq("U_insufficient_or_conflicting")).any() or
            (u & a.subtype.ne("Unresolved")).any()):
        raise ValueError("Flags and calls do not match the workflow rules")
    reason = a.tier.copy()
    reason.loc[high & ~other] = "ambient_only"
    reason.loc[high & other] = "ambient_plus_other"
    reason.loc[~high & other] = "other_review"
    data = a[["library", "identity"]].assign(
        reason=reason, glial_review=panel, unresolved_subtype_only=(~u & a.subtype.eq("Unresolved")))
    counts = data.groupby(["library", "identity", "reason"], as_index=False, observed=True).agg(
        nuclei=("reason", "size"), glial_review=("glial_review", "sum"),
        unresolved_subtype_only=("unresolved_subtype_only", "sum"))
    totals = counts.groupby("library").nuclei.transform("sum")
    counts["library_total"] = totals
    counts["fraction_of_library"] = counts.nuclei / totals
    if counts.nuclei.sum() != len(a):
        raise ValueError("Unaccounted nuclei")
    return counts


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("annotation", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    t = pd.read_csv(args.annotation, usecols=FIELDS, sep="\t", keep_default_na=False, dtype=str)
    summarize(t).to_csv(args.output, sep="\t", index=False, mode="x")
