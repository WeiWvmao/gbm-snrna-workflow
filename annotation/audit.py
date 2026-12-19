"""Independently reconstruct all hierarchies from the 99 unconditioned weights."""
import numpy as np
import pandas as pd


def table(file):
    return pd.read_csv(file, sep="\t", keep_default_na=False, dtype=str)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def same(observed, predicted, label):
    given = pd.to_numeric(observed, errors="raise").to_numpy()
    check(np.allclose(given, predicted, atol=1e-8, rtol=0), "Mismatched scores: " + label)


def verify_top(sub, mat, field):
    # An empty leading label is mandatory for a numerical tie.
    value = mat.to_numpy()
    first = value.max(1)
    second = np.partition(value, -2)[:, -2] if mat.shape[1] > 1 else np.zeros(len(first))
    top_name = mat.columns.to_numpy()[value.argmax(1)]
    top_name[first - second <= 1e-10] = ""
    check(np.array_equal(sub[field], top_name), "Wrong winning label: " + field)
    same(sub[field + "_score"], first, field)
    same(sub[field + "_second_score"], second, field + "_second")
    same(sub[field + "_margin"], first - second, field + "_margin")
    col = mat.columns.get_indexer(sub[field + "_second"])
    check(np.all((col >= 0) == (second > 0)), "Missing runner-up: " + field)
    i = np.flatnonzero(col >= 0)
    check(np.allclose(value[i, col[i]], second[i], rtol=0, atol=1e-8), "Wrong runner-up: " + field)


def audit(ref, results, libs, cells):
    key = table(ref / "classes.tsv").set_index("fine", verify_integrity=True)
    check(len(key) == 99 and key.binary.eq("Malignant").sum() == 28, "Check reference hierarchy")
    h = key.binary.eq("TME")
    my = key.middle.eq("Myeloid")
    check(not my[~h].any() and my.sum() > 0, "Check myeloid labels")
    if cells is not None:
        expected = table(cells)
        check(expected.cell_id.is_unique and set(expected.library) == set(libs), "Cohort coverage mismatch")
    cohort, summaries, composition = set(), [], []
    for index, lib in enumerate(libs, 1):
        d = table(results / (lib + ".atlas.tsv.gz")).set_index("cell_id", verify_integrity=True)
        weights = table(results / (lib + ".scores.tsv.gz")).set_index("cell_id", verify_integrity=True)
        check(d.index.equals(weights.index) and weights.columns.equals(key.index), lib + " key mismatch")
        check(len(d) and "" not in d.index and d.library.eq(lib).all(), lib + " query identity mismatch")
        check(cohort.isdisjoint(d.index), "Repeated query IDs across libraries")
        cohort.update(d.index)
        if cells is not None:
            check(set(expected.cell_id[expected.library == lib]) == set(d.index), lib + " missing query nuclei")
        qc = table(results / (lib + ".qc.tsv"))
        check(len(qc) == 1 and qc.library.iat[0] == lib and int(qc.query_n.iat[0]) == len(d)
              and int(qc.anchors.iat[0]) >= 50 and int(qc.features.iat[0]) == 2000
              and int(qc.seed.iat[0]) == 201219 + index, lib + " QC metadata mismatch")
        w = weights.astype(float)
        check(np.isfinite(w.values).all() and w.values.min() >= 0 and
              np.allclose(w.sum(1), 1, rtol=0, atol=1e-5), lib + " invalid transfer weights")
        p, q = w.loc[:, ~h].sum(1), w.loc[:, h].sum(1)
        states = np.where((p - q).abs() <= 1e-10, "Tie", np.where(p > q, "Malignant", "TME"))
        check(np.array_equal(states, d.binary), lib + " binary mismatch")
        same(d.malignant_score, p, "malignant")
        same(d.host_score, q, "host")
        same(d.myeloid_score, w.loc[:, my].sum(1), "myeloid")
        same(d.binary_margin, (p - q).abs(), "binary margin")

        def combine(mask, level):
            return w.loc[:, mask].T.groupby(key.loc[mask, level], sort=False).sum().T

        verify_top(d, w, "global_fine")
        verify_top(d, combine(~h, "middle"), "m9")
        verify_top(d, combine(~h, "coarse"), "m4")
        verify_top(d, combine(h, "middle"), "h8")
        verify_top(d, w.loc[:, my], "my")
        for group, mask in (("Malignant", ~h), ("TME", h)):
            side = d.binary == group
            if side.any():
                verify_top(d.loc[side], combine(mask, "middle").loc[side], "middle")
            for label in d.middle[side].unique():
                if label:
                    ix = side & d.middle.eq(label)
                    verify_top(d.loc[ix], w.loc[ix, mask & key.middle.eq(label)], "fine")
        check(d.fine[d.middle == ""].eq("").all() and d.middle[d.binary == "Tie"].eq("").all(),
              lib + " tie assigned a subtype")
        check(d.ambiguous.str.upper().eq("TRUE").equals(d.fine.str.contains("Ambiguous", case=False)),
              lib + " ambiguous class mishandled")
        summary = qc.iloc[0].to_dict()
        summary.update(max_weight_error=np.max(np.abs(w.sum(1) - 1)), hierarchy_checks="PASS",
                       m9_not_global_fine_parent=int(((d.binary == "Malignant") & d.m9.ne("") &
                           (d.m9 != d.global_fine.map(key.middle))).sum()),
                       query_checked="yes" if cells is not None else "not_supplied")
        summaries.append(summary)
        comp = d.groupby(["library", "binary", "middle"], sort=True).size().reset_index(name="n")
        comp["fraction_all"] = comp.n / len(d)
        composition.append(comp)
        print(lib, len(d), "PASS", flush=True)
    pd.concat(composition).to_csv(results / "middle_counts.tsv", sep="\t", index=False, mode="x")
    pd.DataFrame(summaries).to_csv(results / "atlas_qc.tsv", sep="\t", index=False, mode="x")
    print("PASS", len(libs), "libraries", len(cohort), "unique nuclei")
