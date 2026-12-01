"""
crossdisease.py -- which features are changed in several diseases (shared) and which in one (specific).

For every disease of the loaded data: patients' samples at one site (lesional by default, baseline visit) against
healthy volunteers (their healthy or non-lesional skin; for blood and plasma the same site), one value per person,
Mann-Whitney U and a Benjamini-Hochberg q per disease. The effect is the difference of the medians on the analysis
scale (ln for concentrations, the page's transform for shares). Healthy volunteers of the disease's own studies are
used when there are at least three, else all healthy volunteers (noted).

A feature is
    shared     significant in two or more diseases, all in the same direction
    specific   significant in one disease only
    opposite   significant in two or more diseases, in opposite directions
Exploratory: diseases differ in study, centre, body site and treatment history, which this does not adjust for.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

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
    """Long table: disease, feature, n patients, n healthy, median patients, median healthy, effect, p, q."""
    notes = []
    dis, hv = _disease(md), _healthy(md)
    use = _baseline(md) if baseline_only else pd.Series(True, index=md.index)
    sites = md["site"].astype(str)
    h_sites = SKIN_HEALTHY_SITES if site in ("lesional", "non-lesional") else (site,)
    rows = []
    for d in sorted(x for x in dis.dropna().unique()):
        p_mask = dis.eq(d) & sites.eq(site) & use
        studies = set(md.loc[p_mask, "study"].astype(str))
        h_mask = hv & sites.isin(h_sites) & use
        own = h_mask & md["study"].astype(str).isin(studies)
        if md.loc[own, "patient"].nunique() >= MIN_N:
            h_mask = own
        elif md.loc[h_mask, "patient"].nunique() >= MIN_N:
            notes.append(f"{d}: fewer than {MIN_N} healthy volunteers in its own studies; all healthy volunteers used")
        p = values.loc[p_mask[p_mask].index].groupby(md.loc[p_mask, "patient"].astype(str).values).mean()
        h = values.loc[h_mask[h_mask].index].groupby(md.loc[h_mask, "patient"].astype(str).values).mean()
        if len(p) < MIN_N or len(h) < MIN_N:
            notes.append(f"{d}: too few patients ({len(p)}) or healthy volunteers ({len(h)}) at this site")
            continue
        part = []
        for f in values.columns:
            a, b = p[f].dropna(), h[f].dropna()
            if len(a) < MIN_N or len(b) < MIN_N:
                continue
            try:
                pv = float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
            except ValueError:
                pv = np.nan
            part.append({"disease": d, "feature": f, "n patients": len(a), "n healthy": len(b),
                         "median patients": a.median(), "median healthy": b.median(),
                         "effect": a.median() - b.median(), "p": pv})
        part = pd.DataFrame(part)
        if not part.empty:
            part["q"] = RS.bh(part["p"])
            rows.append(part)
    if not rows:
        return pd.DataFrame(columns=["disease", "feature", "n patients", "n healthy", "median patients",
                                     "median healthy", "effect", "p", "q"]), notes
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
