"""
crossdisease.py -- which features are changed in several diseases (shared) and which in one (specific).

For every disease of the loaded data: patients' samples at one site (lesional by default, baseline visit) against
healthy volunteers (their healthy or non-lesional skin; for blood and plasma the same site), one value per person,
Mann-Whitney U and a Benjamini-Hochberg q per disease. The effect is the difference of the medians on the analysis
scale (ln for concentrations, the page's transform for shares). Patients are compared with the healthy volunteers
of their OWN study only: another study's volunteers differ in batch (sampling, storage, extraction, run), which
would look like disease (batch.py). With several studies of one disease the per-study Mann-Whitney tests are
combined (Stouffer, weighted by size) and the effect is the size-weighted mean of the per-study median
differences. A study without its own healthy volunteers is left out (noted).

A feature is
    shared     significant in two or more diseases, all in the same direction
    specific   significant in one disease only
    opposite   significant in two or more diseases, in opposite directions
Exploratory: diseases still differ in study, centre, body site and treatment history: a feature 'specific' to a
disease of one study can be that study's batch, which only its own volunteers can partly control.
"""
from __future__ import annotations

import pandas as pd

import response as RS
import study_config as SC

HEALTHY = "healthy"
SKIN_HEALTHY_SITES = ("healthy", "non-lesional")
MIN_N = 3


def _disease(md):
    return md["group"].map(lambda g: SC.disease_of(g) if isinstance(g, str) else None)


def _healthy(md):
    return md["group"].astype(str).str.lower().eq(HEALTHY)


def _baseline(md):
    tp = md["timepoint"].astype(object).where(md["timepoint"].notna(), "").astype(str)
    has_base = tp.eq("baseline").groupby(md["patient"].astype(str)).transform("any")
    return tp.eq("baseline") | ~has_base                 # baseline, or every visit of a patient without one


def disease_effects(values: pd.DataFrame, md: pd.DataFrame, site: str = "lesional",
                    baseline_only: bool = True) -> tuple[pd.DataFrame, list]:
    """Long table: disease, feature, n patients, n healthy, median patients, median healthy, effect, p, q, studies.
    Patients are compared with the healthy volunteers of their own study only (batch: batch.py); with several
    studies of a disease the per-study tests are combined (batch.stratified_mwu). A study without at least
    MIN_N of its own healthy volunteers at this site is left out, with a note."""
    import batch as B
    notes = []
    dis, hv = _disease(md), _healthy(md)
    use = _baseline(md) if baseline_only else pd.Series(True, index=md.index)
    sites = md["site"].astype(str)
    study = md["study"].astype(str)
    h_sites = SKIN_HEALTHY_SITES if site in ("lesional", "non-lesional") else (site,)
    h_mask = hv & sites.isin(h_sites) & use
    rows = []
    for d in sorted(x for x in dis.dropna().unique()):
        p_mask = dis.eq(d) & sites.eq(site) & use
        own, other = [], []
        for s in sorted(set(study[p_mask])):
            n_p = md.loc[p_mask & study.eq(s), "patient"].nunique()
            n_h = md.loc[h_mask & study.eq(s), "patient"].nunique()
            (own if n_p >= MIN_N and n_h >= MIN_N else other).append(s)
        if other:
            notes.append(f"{d}: study {', '.join(other)} left out: fewer than {MIN_N} of its own patients or healthy "
                         f"volunteers at this site (not compared with other studies' volunteers: batch). Lesional "
                         f"against non-lesional skin of the same patients is the comparison without batch there.")
        if not own:
            notes.append(f"{d}: no study with at least {MIN_N} of its own patients and healthy volunteers")
            continue
        pm, hm = p_mask & study.isin(own), h_mask & study.isin(own)
        key_p = study[pm] + "|" + md.loc[pm, "patient"].astype(str)
        key_h = study[hm] + "|" + md.loc[hm, "patient"].astype(str)
        p = values.loc[pm[pm].index].groupby(key_p.values).mean()
        h = values.loc[hm[hm].index].groupby(key_h.values).mean()
        sp, sh = pd.Series(p.index.str.split("|").str[0], index=p.index), \
            pd.Series(h.index.str.split("|").str[0], index=h.index)
        part = []
        for f in values.columns:
            a, b = p[f].dropna(), h[f].dropna()
            if len(a) < MIN_N or len(b) < MIN_N:
                continue
            r = B.stratified_mwu(a, sp, b, sh)
            if not r["strata"]:
                continue
            part.append({"disease": d, "feature": f, "n patients": r["n a"], "n healthy": r["n b"],
                         "median patients": a.median(), "median healthy": b.median(),
                         "effect": r["effect"], "p": r["p"], "studies": r["strata"]})
        part = pd.DataFrame(part)
        if not part.empty:
            part["q"] = RS.bh(part["p"])
            rows.append(part)
    if not rows:
        return pd.DataFrame(columns=["disease", "feature", "n patients", "n healthy", "median patients",
                                     "median healthy", "effect", "p", "studies", "q"]), notes
    return pd.concat(rows, ignore_index=True), notes


def classify_features(effects: pd.DataFrame, q: float = 0.05) -> pd.DataFrame:
    """Per feature: diseases where it is significantly up / down, and its pattern (shared / specific / opposite)."""
    if effects.empty:
        return pd.DataFrame(columns=["feature", "up in", "down in", "n diseases", "pattern"])
    sig = effects[effects["q"] <= q]
    rows = []
    for f, g in effects.groupby("feature"):
        s = sig[sig["feature"] == f]
        up = sorted(s.loc[s["effect"] > 0, "disease"])
        down = sorted(s.loc[s["effect"] < 0, "disease"])
        n = len(up) + len(down)
        pattern = ("none" if n == 0 else f"specific: {(up + down)[0]}" if n == 1
                   else "opposite" if up and down else f"shared ({n} diseases)")
        rows.append({"feature": f, "up in": ", ".join(up), "down in": ", ".join(down), "n diseases": n,
                     "pattern": pattern, "max |effect|": g["effect"].abs().max()})
    out = pd.DataFrame(rows)
    return out.sort_values(["n diseases", "max |effect|"], ascending=[False, False]).reset_index(drop=True)


def effect_matrix(effects: pd.DataFrame, features: list) -> pd.DataFrame:
    """features x diseases of effects (for a heatmap)."""
    if effects.empty:
        return pd.DataFrame()
    m = effects.pivot_table(index="feature", columns="disease", values="effect")
    return m.reindex([f for f in features if f in m.index])
