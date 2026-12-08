"""
response.py -- responders and non-responders to treatment, and what tells them apart.

RESPONSE  from the metadata's global_severity (the disease's global score: EASI, PASI, IHS4, UAS7, CLASI-A, mSWAT) at
          baseline and at a later visit, with the rule of the disease in studies.toml ([diseases.X].response):
            reduction  responder when the score fell by at least `responder` (share of baseline), partial when by at
                       least `partial`, complete when by at least `complete`
            at_most    responder when the later score is at most `responder`, complete when at most `complete`
          One response per patient (study + patient number); healthy volunteers, diseases without a rule and
          patients of an observational study (studies.toml: observational = true; a change of score there is the
          natural course) get none. The patient's treatment comes from the metadata's `treatment` column: compare
          responders within one treatment where the study has several.

BASELINE  which features differ at baseline between responders (complete + responder) and non-responders:
          one value per patient (mean of that patient's baseline samples at the chosen site), Mann-Whitney U,
          Benjamini-Hochberg q over the features tested. Partial responders are left out of the comparison.
CHANGE    which features change differently: per patient the later value minus the baseline value, responders vs
          non-responders, Mann-Whitney U and BH q.

STUDIES   with patients of several studies, responders are compared with non-responders of the same study and the
          per-study tests combined (batch.stratified_mwu: Stouffer, weighted by size; difference = size-weighted mean
          of the per-study median differences), so that a batch difference between studies cannot pass for one
          between responders; column 'studies' names the studies that took part.

All of it is exploratory: small groups per treatment, no adjustment for treatment (other than choosing one). The
protocol's own analysis
(mixed models for repeated measures) is for the statisticians; this shows where to look.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

import skin_engine as E
import study_config as SC

LEVELS = ("complete", "responder", "partial", "non-responder")
RESPONDING = ("complete", "responder")
ORDER = {t: i for i, t in enumerate(E.TIMEPOINT_ORDER)}
MIN_GROUP = 3


def bh(p: pd.Series) -> pd.Series:
    """Benjamini-Hochberg q-values (NaN stays NaN)."""
    p = pd.Series(p, dtype=float)
    ok = p.dropna().sort_values()
    if ok.empty:
        return p * np.nan
    n = len(ok)
    q = (ok * n / np.arange(1, n + 1)).iloc[::-1].cummin().iloc[::-1].clip(upper=1.0)
    return q.reindex(p.index)


def _disease(md: pd.DataFrame) -> pd.Series:
    return md["group"].map(lambda g: SC.disease_of(g) if isinstance(g, str) else None)


def _treatment(md: pd.DataFrame) -> pd.Series:
    if "treatment" not in md:
        return pd.Series("", index=md.index)
    t = md["treatment"].astype(object)
    return t.where(t.notna(), "").astype(str).str.strip()


def _tp(md: pd.DataFrame) -> pd.Series:
    return md["timepoint"].astype(object).where(md["timepoint"].notna(), "").astype(str)


def judge(baseline: float, later: float, rule: dict) -> str | None:
    """The response level of one patient (None when it cannot be told)."""
    if not rule or pd.isna(baseline) or pd.isna(later):
        return None
    if rule.get("rule") == "at_most":
        if "complete" in rule and later <= rule["complete"]:
            return "complete"
        return "responder" if later <= rule["responder"] else "non-responder"
    if baseline <= 0:
        return None
    frac = (baseline - later) / baseline
    if "complete" in rule and frac >= rule["complete"]:
        return "complete"
    if frac >= rule["responder"]:
        return "responder"
    if "partial" in rule and frac >= rule["partial"]:
        return "partial"
    return "non-responder"


def classify(md: pd.DataFrame, at: str | None = None) -> pd.DataFrame:
    """One row per patient with a disease that has a response rule: disease, score name, baseline and later
    timepoint and score, change (share of baseline), response. `at`: the later visit (a dashboard timepoint); None =
    the patient's latest visit after baseline."""
    cols = ["patient", "study", "disease", "treatment", "score", "baseline_visit", "baseline", "later_visit", "later",
            "change", "response", "rule"]
    if md.empty or "global_severity" not in md:
        return pd.DataFrame(columns=cols).set_index("patient")
    d = pd.DataFrame({"patient": md["patient"].astype(str), "study": md["study"].astype(str), "disease": _disease(md),
                      "tp": _tp(md), "score": pd.to_numeric(md["global_severity"], errors="coerce"),
                      "treatment": _treatment(md)})
    d = d[d["disease"].notna() & d["tp"].isin(ORDER) & d["tp"].ne("screening")
          & ~d["study"].map(SC.observational).astype(bool)]
    rows = []
    for (patient, disease), g in d.groupby(["patient", "disease"]):
        rule = SC.response_rule(disease)
        if not rule:
            continue
        per_tp = g.groupby("tp")["score"].median().dropna()
        if per_tp.empty:
            continue
        visits = sorted(per_tp.index, key=ORDER.get)
        b_tp = "baseline" if "baseline" in per_tp.index else visits[0]
        later = [t for t in visits if ORDER[t] > ORDER[b_tp]]
        l_tp = (at if at in later else None) if at else (later[-1] if later else None)
        b = per_tp[b_tp]
        lv = per_tp[l_tp] if l_tp else np.nan
        treatment = "; ".join(dict.fromkeys(t for t in g["treatment"] if t))
        rows.append({"patient": patient, "study": g["study"].iloc[0], "disease": disease, "treatment": treatment,
                     "score": rule.get("score", ""),
                     "baseline_visit": b_tp, "baseline": b, "later_visit": l_tp or "", "later": lv,
                     "change": (b - lv) / b if l_tp and b and b > 0 else np.nan,
                     "response": judge(b, lv, rule), "rule": rule.get("name", "")})
    return pd.DataFrame(rows, columns=cols).set_index("patient")


def summary(table: pd.DataFrame) -> pd.DataFrame:
    """Patients per disease (and treatment, when the metadata has one) and response level (and without a later
    visit)."""
    if table.empty:
        return pd.DataFrame()
    t = table.assign(response=table["response"].fillna("no later visit"),
                     treatment=table["treatment"].replace("", "not recorded") if "treatment" in table else "not recorded")
    by = ["disease", "treatment"] if t["treatment"].ne("not recorded").any() else ["disease"]
    out = pd.crosstab([t[c] for c in by], t["response"])
    cols = [c for c in (*LEVELS, "no later visit") if c in out.columns]
    out = out[cols]
    out["rule"] = t.groupby(by)["rule"].first()
    return out


def observational_studies(md: pd.DataFrame) -> list:
    """The observational studies of these samples whose patients have a disease with a response rule (no response
    is computed for them)."""
    if md.empty:
        return []
    d = pd.DataFrame({"study": md["study"].astype(str), "disease": _disease(md)}).dropna()
    return sorted({s for s, dis in zip(d["study"], d["disease"]) if SC.observational(s) and SC.response_rule(dis)})


def _per_patient(values: pd.DataFrame, md: pd.DataFrame, mask: pd.Series) -> pd.DataFrame:
    v = values.loc[mask[mask].index]
    return v.groupby(md.loc[v.index, "patient"].astype(str).values).mean()


def _mw(a: pd.Series, b: pd.Series) -> float:
    a, b = a.dropna(), b.dropna()
    if len(a) < MIN_GROUP or len(b) < MIN_GROUP or (a.nunique() < 2 and b.nunique() < 2 and a.iloc[0] == b.iloc[0]):
        return np.nan
    try:
        return float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
    except ValueError:
        return np.nan


def _compare(a: pd.DataFrame, b: pd.DataFrame, study: pd.Series, f: str) -> dict:
    """a vs b for one feature, within study when the patients come from several (batch: batch.py)."""
    import batch as B
    x, y = a[f].dropna(), b[f].dropna()
    study = study[~study.index.duplicated()]
    if study.reindex(pd.Index(x.index).append(pd.Index(y.index))).nunique() > 1:
        r = B.stratified_mwu(x, study, y, study)
        return {"difference": r["effect"], "p": r["p"], "studies": r["strata"]}
    return {"difference": x.median() - y.median(), "p": _mw(x, y), "studies": ""}


def _groups(table: pd.DataFrame, disease: str | None):
    t = table if disease is None else table[table["disease"] == disease]
    return (set(t.index[t["response"].isin(RESPONDING)]), set(t.index[t["response"].eq("non-responder")]))


def baseline_comparison(values: pd.DataFrame, md: pd.DataFrame, table: pd.DataFrame, site: str = "lesional",
                        disease: str | None = None) -> pd.DataFrame:
    """Per feature: baseline value of responders vs non-responders (one value per patient)."""
    resp, non = _groups(table, disease)
    tp = _tp(md)
    base_visit = table["baseline_visit"].to_dict()
    is_base = pd.Series([base_visit.get(p) == t for p, t in zip(md["patient"].astype(str), tp)], index=md.index)
    mask = is_base & md["site"].astype(str).eq(site)
    pp = _per_patient(values, md, mask)
    a, b = pp.loc[pp.index.isin(resp)], pp.loc[pp.index.isin(non)]
    study = table["study"].astype(str)
    rows = [{"feature": f, "n responders": int(a[f].notna().sum()), "n non-responders": int(b[f].notna().sum()),
             "median responders": a[f].median(), "median non-responders": b[f].median(),
             **_compare(a, b, study, f)} for f in pp.columns]
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["q"] = bh(out["p"])
    return out.sort_values(["p", "feature"], na_position="last").reset_index(drop=True)


def change_comparison(values: pd.DataFrame, md: pd.DataFrame, table: pd.DataFrame, site: str = "lesional",
                      disease: str | None = None) -> pd.DataFrame:
    """Per feature: change from baseline to the later visit of the response table, responders vs non-responders."""
    resp, non = _groups(table, disease)
    tp = _tp(md)
    pat = md["patient"].astype(str)
    at_site = md["site"].astype(str).eq(site)
    b_mask = pd.Series([table["baseline_visit"].get(p) == t for p, t in zip(pat, tp)], index=md.index) & at_site
    l_mask = pd.Series([table["later_visit"].get(p) == t and t != "" for p, t in zip(pat, tp)], index=md.index) & at_site
    delta = _per_patient(values, md, l_mask) - _per_patient(values, md, b_mask)
    delta = delta.dropna(how="all")
    a, b = delta.loc[delta.index.isin(resp)], delta.loc[delta.index.isin(non)]
    study = table["study"].astype(str)
    rows = [{"feature": f, "n responders": int(a[f].notna().sum()), "n non-responders": int(b[f].notna().sum()),
             "change responders": a[f].median(), "change non-responders": b[f].median(),
             **_compare(a, b, study, f)} for f in delta.columns]
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out["q"] = bh(out["p"])
    return out.sort_values(["p", "feature"], na_position="last").reset_index(drop=True)


def sample_response(md: pd.DataFrame, table: pd.DataFrame) -> pd.Series:
    """The response of every sample's patient ('' for none)."""
    return md["patient"].astype(str).map(table["response"].dropna().to_dict()).fillna("")
