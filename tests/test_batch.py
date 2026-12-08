"""Batch effects (batch.py) and comparisons kept within a study (literature check, cross-disease, response,
subtypes). Synthetic data only."""
import numpy as np
import pandas as pd
import pytest

import batch as B
import crossdisease as CD


# =============================================================== batch.py
def test_combat_removes_the_batch_and_keeps_the_disease():
    rng = np.random.default_rng(1)
    batch = np.repeat(["A", "B"], 40)
    group = np.tile(np.repeat(["healthy", "disease"], 20), 2)
    X = rng.normal(0, 1, (80, 30))
    X[group == "disease", :5] += 2.0
    X[batch == "B"] += 3.0
    X = pd.DataFrame(X)
    before = B.permanova(B.euclidean(X).to_numpy(), batch, n_perm=49)["R2"]
    C = B.combat(X, batch, pd.DataFrame({"g": group}))
    after = B.permanova(B.euclidean(C).to_numpy(), batch, n_perm=49)["R2"]
    assert before > 0.5 and after < 0.05
    kept = C[group == "disease"].iloc[:, :5].mean().mean() - C[group == "healthy"].iloc[:, :5].mean().mean()
    assert 1.5 < kept < 2.5
    assert B.protected_in_every_batch(batch, group)
    assert not B.protected_in_every_batch(batch, np.where(batch == "A", "healthy", "disease"))


def test_a_batch_shift_between_studies_is_no_difference_between_groups():
    rng = np.random.default_rng(2)
    # study 1: 4 patients, 12 volunteers; study 2 (+5 batch shift): 12 patients, 4 volunteers; no disease effect
    a = pd.Series(np.r_[rng.normal(0, 1, 4), rng.normal(5, 1, 12)])
    sa = pd.Series(["s1"] * 4 + ["s2"] * 12)
    b = pd.Series(np.r_[rng.normal(0, 1, 12), rng.normal(5, 1, 4)])
    sb = pd.Series(["s1"] * 12 + ["s2"] * 4)
    from scipy.stats import mannwhitneyu
    assert mannwhitneyu(a, b).pvalue < 0.05                      # pooled: the batch looks like disease
    r = B.stratified_mwu(a, sa, b, sb)
    assert r["p"] > 0.05 and abs(r["effect"]) < 1 and r["strata"] == "s1, s2"
    one = B.stratified_mwu(a[4:], sa[4:], b[12:], sb[12:])       # one stratum: the ordinary test
    assert one["p"] == pytest.approx(mannwhitneyu(a[4:], b[12:], alternative="two-sided").pvalue, rel=1e-6)


def test_confounding_and_centring():
    md = pd.DataFrame({"study": ["1"] * 6 + ["2"] * 6, "group": ["MF", "healthy"] * 6,
                       "timepoint": ["baseline"] * 6 + ["follow-up"] * 6, "site": "lesional", "batch": ""})
    conf = B.confounding(md).set_index("factor")
    assert conf.loc["timepoint", "Cramér's V"] == pytest.approx(1.0)
    assert conf.loc["group", "Cramér's V"] == pytest.approx(0.0)
    assert conf.loc["timepoint", "verdict"].startswith("confounded")
    v = pd.DataFrame({"x": [1.0, 2, 3, 11, 12, 13]})
    assert list(B.centre_within(v, ["a"] * 3 + ["b"] * 3)["x"]) == [-1, 0, 1, -1, 0, 1]


def test_study_effect_and_bridge():
    rng = np.random.default_rng(3)
    rows, vals = [], []
    for study, shift in (("1947", 0.0), ("2230", 2.0)):
        for i in range(8):
            for grp in ("healthy", "MF"):
                p = f"{study}|{grp}{i}"
                rows.append({"study": study, "patient": p, "group": grp, "site": "lesional",
                             "person": "bridge1" if (grp == "MF" and i == 0) else p})
                vals.append(rng.normal(shift + (1.0 if grp == "MF" else 0), 0.3, 6))
    md = pd.DataFrame(rows)
    X = pd.DataFrame(vals, index=md.index)
    eff = B.study_effect(X, md, n_perm=49).set_index("comparison")
    assert eff.loc["healthy volunteers, between studies", "R2"] > 0.5          # the batch
    assert "same person in two studies" in eff.index
    br = B.bridge_distances(B.euclidean(X), md)
    assert set(br["pair"]) == {B.SAME_PERSON, B.TWO_PERSONS} and br.attrs["persons"] == ["bridge1"]
    top = B.batch_features(X, md)
    assert len(top) and (top["p"] < 0.05).all()


# =============================================================== comparisons within a study
def test_patients_are_compared_with_their_own_studys_volunteers_only():
    rng = np.random.default_rng(4)
    rows, vals = [], []
    for study, n_hv, shift in (("1947", 6, 0.0), ("2230", 0, 3.0)):     # 2230: no own volunteers, + batch
        for i in range(6):
            rows.append({"study": study, "patient": f"{study}-{i}", "group": "MF", "site": "lesional",
                         "timepoint": "baseline"})
            vals.append([rng.normal(shift + 0.0, 0.2)])
        for i in range(n_hv):
            rows.append({"study": study, "patient": f"{study}-h{i}", "group": "healthy", "site": "healthy",
                         "timepoint": "baseline"})
            vals.append([rng.normal(shift, 0.2)])
    md = pd.DataFrame(rows)
    values = pd.DataFrame(vals, index=md.index, columns=["f"])
    eff, notes = CD.disease_effects(values, md, "lesional")
    assert eff["studies"].iloc[0] == "1947" and eff["n patients"].iloc[0] == 6 and eff["p"].iloc[0] > 0.05
    assert any("2230" in n and "left out" in n for n in notes)


def test_subtypes_report_the_study_and_can_centre_within_it():
    import subtypes as ST
    rng = np.random.default_rng(5)
    rows, vals = [], []
    for study, shift in (("A", 0.0), ("B", 4.0)):
        for i in range(10):
            rows.append({"study": study, "patient": f"{study}{i}", "group": "MF", "site": "lesional",
                         "timepoint": "baseline", "global_severity": float(i)})
            vals.append(rng.normal(shift, 1, 40))
    md = pd.DataFrame(rows)
    values = pd.DataFrame(vals, index=md.index, columns=[f"f{i}" for i in range(40)])
    z, info = ST.patient_profiles(values, md)
    lab = ST.cluster(z, k=2)["labels"]
    assoc = ST.associations(lab, info).set_index("variable")
    assert assoc.loc["study", "p"] < 0.001                                   # the clusters are the studies
    zc, _ = ST.patient_profiles(values, md, within_study=True)
    assert zc.groupby(info["study"]).mean().abs().max().max() < 1.0
