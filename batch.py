"""Batch effects: differences between studies (or sequencing runs, plates) that are not biology, and how the
dashboard keeps them out of comparisons.

WHY       Samples of different studies were taken, stored, extracted and measured at different times, often in
          different runs or labs, so part of every difference between studies is technical. Within a study a
          sequencing run or a measurement plate can do the same, and then it matters what went into which run: when
          all baseline samples were in one run and all follow-ups in another, timepoint and run cannot be told apart.
DIAGNOSE  study_effect: the share of variation (R², PERMANOVA) the study explains among samples that should not
          differ in biology: healthy volunteers of different studies at the same site, and persons who took part in
          two studies (same person on different occasions: batch plus time). confounding: how strongly a factor
          (timepoint, group, site) goes together with a batch column (study, sequencing run): Cramér's V.
KEEP OUT  Comparisons are made within a study and then combined (stratified_mwu: per-study Mann-Whitney combined
          with Stouffer's method weighted by sample size; effect = the size-weighted mean of the per-study median
          differences). Patients are compared with the healthy volunteers of their own study only. Profiles are
          centred within study before they are clustered (centre_within).
CORRECT   combat (Johnson, Li & Rabinovic 2007: location and scale per batch, parametric empirical Bayes, with
          covariates protected) is for pictures only, an ordination of several studies or cohorts, never for tests,
          and only where every batch holds the protected groups (else batch and biology cannot be told apart).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, norm

MIN_N = 3                      # per group and stratum
STRONG = 0.5                   # Cramér's V from which a factor counts as confounded with a batch


# =============================================================== diagnose
def _gower(D: np.ndarray) -> np.ndarray:
    A = -0.5 * D ** 2
    n = len(A)
    J = np.eye(n) - np.ones((n, n)) / n
    return J @ A @ J


def permanova(D, groups, strata=None, n_perm: int = 999, seed: int = 7) -> dict:
    """One-factor PERMANOVA on a distance matrix: R² of `groups` and a permutation p (labels permuted within
    `strata` when given)."""
    D = np.asarray(D, float)
    g = pd.Series(groups).astype(str).to_numpy()
    levels = pd.unique(g)
    n = len(g)
    if len(levels) < 2 or n <= len(levels):
        return {"R2": np.nan, "p": np.nan, "n": n}
    G = _gower(D)
    total = np.trace(G)

    def ss_between(lab):
        s = 0.0
        for lv in pd.unique(lab):
            idx = np.where(lab == lv)[0]
            s += G[np.ix_(idx, idx)].sum() / len(idx)
        return s

    obs = ss_between(g)
    rng = np.random.default_rng(seed)
    st = None if strata is None else pd.Series(strata).astype(str).to_numpy()
    hits = 0
    for _ in range(n_perm):
        if st is None:
            perm = rng.permutation(g)
        else:
            perm = g.copy()
            for s in pd.unique(st):
                idx = np.where(st == s)[0]
                perm[idx] = rng.permutation(g[idx])
        hits += ss_between(perm) >= obs - 1e-12
    return {"R2": float(obs / total) if total > 0 else np.nan, "p": (hits + 1) / (n_perm + 1), "n": n}


def euclidean(X: pd.DataFrame) -> pd.DataFrame:
    """Euclidean distances of the rows of X (log or CLR values; missing values: the column median)."""
    A = X.apply(lambda c: c.fillna(c.median())).to_numpy(float)
    sq = (A ** 2).sum(1)
    D = np.sqrt(np.maximum(sq[:, None] + sq[None, :] - 2 * A @ A.T, 0))
    return pd.DataFrame(D, index=X.index, columns=X.index)


def study_effect(X: pd.DataFrame, md: pd.DataFrame, D: pd.DataFrame | None = None, n_perm: int = 499,
                 seed: int = 7) -> pd.DataFrame:
    """How much the study explains where biology should not differ. X: samples x features (log / CLR scale) or D:
    a distance matrix of those samples. Rows: comparison, site, studies, n, R2, p, what it means."""
    D = euclidean(X) if D is None else D
    md = md.loc[D.index]
    rows = []
    study, site, group = md["study"].astype(str), md["site"].astype(str), md["group"].astype(str).str.lower()
    healthy = group.eq("healthy")
    for s in sorted(site[healthy].unique()):
        m = healthy & site.eq(s)
        counts = study[m].value_counts()
        keep = counts[counts >= MIN_N].index
        m = m & study.isin(keep)
        if len(keep) >= 2:
            one = md[m].groupby("patient").head(1).index           # one sample per person: persons are the units
            r = permanova(D.loc[one, one].to_numpy(), study[one], n_perm=n_perm, seed=seed)
            rows.append({"comparison": "healthy volunteers, between studies", "site": s,
                         "studies": ", ".join(keep), "n": r["n"], "R2": r["R2"], "p": r["p"],
                         "meaning": "same population and site: what the study explains here is batch "
                                    "(and differences in who was recruited)"})
    br = bridge_distances(D, md)
    if not br.empty:
        within = br.loc[br["pair"].eq(SAME_PERSON), "distance"].to_numpy()
        between = br.loc[br["pair"].eq(TWO_PERSONS), "distance"].to_numpy()
        if len(within) and len(between):
            rows.append({"comparison": "same person in two studies", "site": "all",
                         "studies": ", ".join(sorted(md.loc[md["person"].isin(br.attrs["persons"]), "study"]
                                                     .astype(str).unique())),
                         "n": len(br.attrs["persons"]), "R2": np.nan,
                         "p": float((between <= np.median(within)).mean()),
                         "meaning": f"median distance of one person across studies {np.median(within):.2f} vs "
                                    f"two persons within a study {np.median(between):.2f}; p = share of "
                                    f"two-person pairs closer than the median same-person pair (small: the "
                                    f"person dominates, large: study or time does)"})
    if study.nunique() > 1:
        one = md.groupby(["patient", "site"]).head(1).index
        r = permanova(D.loc[one, one].to_numpy(), study[one], strata=site[one], n_perm=n_perm, seed=seed)
        rows.append({"comparison": "all samples, between studies (within site)", "site": "all",
                     "studies": ", ".join(sorted(study.unique())), "n": r["n"], "R2": r["R2"], "p": r["p"],
                     "meaning": "batch and biology together (studies differ in disease and severity)"})
        r = permanova(D.loc[one, one].to_numpy(), group[one], strata=study[one], n_perm=n_perm, seed=seed)
        rows.append({"comparison": "all samples, between groups (within study)", "site": "all",
                     "studies": ", ".join(sorted(study.unique())), "n": r["n"], "R2": r["R2"], "p": r["p"],
                     "meaning": "for scale: what the disease group explains inside the studies"})
    return pd.DataFrame(rows, columns=["comparison", "site", "studies", "n", "R2", "p", "meaning"])


SAME_PERSON, TWO_PERSONS = "same person, two studies", "two persons, one study"


def bridge_distances(D: pd.DataFrame, md: pd.DataFrame, max_pairs: int = 5000, seed: int = 7) -> pd.DataFrame:
    """Persons who took part in two studies (column 'person') are a bridge: the distance between their samples of
    the two studies (same site) holds batch and time, not who they are. Rows: pair (SAME_PERSON | TWO_PERSONS),
    site, distance; TWO_PERSONS: pairs of different persons within one study at the same site, for comparison."""
    out = pd.DataFrame(columns=["pair", "site", "distance"])
    out.attrs["persons"] = []
    if "person" not in md:
        return out
    md = md.loc[D.index]
    two = md.groupby("person")["study"].nunique()
    persons = list(two[two > 1].index)
    if not persons:
        return out
    rows = []
    rng = np.random.default_rng(seed)
    st, site, pers = md["study"].astype(str), md["site"].astype(str), md["person"]
    for s in sorted(site.unique()):
        at = md.index[site.eq(s)]
        for p in persons:
            idx = [i for i in at if pers[i] == p]
            for i, a in enumerate(idx):
                for b in idx[i + 1:]:
                    if st[a] != st[b]:
                        rows.append((SAME_PERSON, s, D.at[a, b]))
        for stdy in sorted(st[at].unique()):
            idx = [i for i in at if st[i] == stdy]
            if len(idx) < 2:
                continue
            for _ in range(min(max_pairs, len(idx) * (len(idx) - 1) // 2)):
                a, b = rng.choice(idx, 2, replace=False)
                if pers[a] != pers[b]:
                    rows.append((TWO_PERSONS, s, D.at[a, b]))
    out = pd.DataFrame(rows, columns=["pair", "site", "distance"])
    out.attrs["persons"] = persons
    return out


def batch_features(values: pd.DataFrame, md: pd.DataFrame, top: int = 15) -> pd.DataFrame:
    """Features that differ most between the studies' HEALTHY volunteers (same site, one value per person,
    Kruskal-Wallis): the features a batch moves most. Rows: feature, site, studies, spread (largest minus
    smallest study median), p."""
    from scipy.stats import kruskal
    healthy = md["group"].astype(str).str.lower().eq("healthy")
    rows = []
    for s in sorted(md.loc[healthy, "site"].astype(str).unique()):
        m = healthy & md["site"].astype(str).eq(s)
        sub = md[m]
        if sub["study"].nunique() < 2:
            continue
        v = values.loc[sub.index].groupby([sub["study"].astype(str).values, sub["patient"].astype(str).values]).mean()
        studies = v.index.get_level_values(0)
        for f in v.columns:
            groups = [v.loc[studies == x, f].dropna() for x in pd.unique(studies)]
            groups = [g for g in groups if len(g) >= MIN_N]
            if len(groups) < 2:
                continue
            try:
                p = float(kruskal(*groups).pvalue)
            except ValueError:
                continue
            med = [g.median() for g in groups]
            rows.append({"feature": f, "site": s, "studies": len(groups), "spread": max(med) - min(med), "p": p})
    out = pd.DataFrame(rows, columns=["feature", "site", "studies", "spread", "p"])
    return out.sort_values("p").head(top).reset_index(drop=True)


def cramers_v(a, b) -> float:
    tab = pd.crosstab(pd.Series(a).astype(str).to_numpy(), pd.Series(b).astype(str).to_numpy())
    if min(tab.shape) < 2:
        return np.nan
    n = tab.to_numpy().sum()
    exp = np.outer(tab.sum(axis=1), tab.sum(axis=0)) / n
    chi2 = float(((tab.to_numpy() - exp) ** 2 / np.where(exp > 0, exp, np.nan)).sum())
    return float(np.sqrt(chi2 / (n * (min(tab.shape) - 1))))


def confounding(md: pd.DataFrame, batches=("study", "batch"), factors=("group", "timepoint", "site")) -> pd.DataFrame:
    """How strongly each factor goes together with each batch column (Cramér's V, 0 = independent, 1 = the same
    split). A batch column that is empty, or has one value, is left out."""
    rows = []
    for b in batches:
        if b not in md or md[b].astype(str).replace({"nan": ""}).eq("").all():
            continue
        bv = md[b].astype(str)
        for f in factors:
            if f not in md or f == b:
                continue
            m = bv.ne("") & bv.ne("nan") & md[f].notna()
            if bv[m].nunique() < 2 or md.loc[m, f].nunique() < 2:
                continue
            within = pd.Series(dtype=float)
            if b != "study" and "study" in md:
                sub = md[m]
                within = pd.Series([cramers_v(g[f], g[b]) for _, g in sub.groupby("study")
                                    if g[b].nunique() > 1 and g[f].nunique() > 1], dtype=float)
            v = cramers_v(md.loc[m, f], bv[m])
            rows.append({"batch": b, "factor": f, "Cramér's V": v,
                         "within studies (max)": float(within.max()) if len(within.dropna()) else np.nan,
                         "verdict": ("confounded: compare within " + b) if v >= STRONG else "independent enough"})
    return pd.DataFrame(rows, columns=["batch", "factor", "Cramér's V", "within studies (max)", "verdict"])


# =============================================================== keep out
def stratified_mwu(a: pd.Series, a_strata: pd.Series, b: pd.Series, b_strata: pd.Series) -> dict:
    """a vs b compared within each stratum (study), then combined: Stouffer's z weighted by sqrt(n a + n b) of the
    per-stratum two-sided Mann-Whitney z (signed by which side ranks higher); effect = the size-weighted mean of the
    per-stratum median differences. Strata with fewer than MIN_N on a side are left out. With one stratum this is
    the ordinary Mann-Whitney test."""
    a, b = pd.Series(a).dropna(), pd.Series(b).dropna()
    sa, sb = pd.Series(a_strata).reindex(a.index), pd.Series(b_strata).reindex(b.index)
    zs, ws, effects, used, na, nb = [], [], [], [], 0, 0
    for s in sorted(set(sa.dropna().astype(str)) & set(sb.dropna().astype(str))):
        x, y = a[sa.astype(str).eq(s)], b[sb.astype(str).eq(s)]
        if len(x) < MIN_N or len(y) < MIN_N:
            continue
        d = float(x.median() - y.median())
        try:
            res = mannwhitneyu(x, y, alternative="two-sided")
            p, u = float(res.pvalue), float(res.statistic)
        except ValueError:
            p, u = 1.0, len(x) * len(y) / 2
        if np.isnan(p):
            p = 1.0
        z = norm.isf(max(p, 1e-300) / 2) * np.sign(u - len(x) * len(y) / 2)     # sign: a above b in rank
        w = np.sqrt(len(x) + len(y))
        zs.append(z), ws.append(w), effects.append((d, len(x) + len(y))), used.append(s)
        na, nb = na + len(x), nb + len(y)
    if not used:
        return {"effect": np.nan, "p": np.nan, "n a": 0, "n b": 0, "strata": ""}
    zc = float(np.dot(ws, zs) / np.sqrt(np.dot(ws, ws)))
    eff = float(sum(d * n for d, n in effects) / sum(n for _, n in effects))
    return {"effect": eff, "p": float(2 * norm.sf(abs(zc))), "n a": na, "n b": nb, "strata": ", ".join(used)}


def centre_within(values: pd.DataFrame, keys) -> pd.DataFrame:
    """values minus the median of their stratum (keys: one label per row), per column: an additive batch shift on
    the log scale is removed, and with it any real difference between the strata."""
    k = pd.Series(keys, index=values.index).astype(str)
    return values - values.groupby(k.to_numpy()).transform("median")


# =============================================================== correct (pictures only)
def combat(X: pd.DataFrame, batch, covariates: pd.DataFrame | None = None, eb: bool = True) -> pd.DataFrame:
    """ComBat (parametric empirical Bayes) on samples x features (log / CLR scale). covariates: columns whose
    effect is protected (e.g. group, site), as dummies. Features with no variance in a batch are left unchanged
    there. For pictures only."""
    Y = X.apply(lambda c: c.fillna(c.median())).to_numpy(float).T          # features x samples
    bt = pd.Series(batch, index=X.index).astype(str).to_numpy()
    levels = list(pd.unique(bt))
    if len(levels) < 2:
        return X.copy()
    B = np.column_stack([(bt == lv).astype(float) for lv in levels])
    cov = (pd.get_dummies(covariates.astype(str), drop_first=True).to_numpy(float)
           if covariates is not None and len(covariates.columns) else np.zeros((len(bt), 0)))
    design = np.column_stack([B, cov])
    beta, *_ = np.linalg.lstsq(design, Y.T, rcond=None)
    nb = B.sum(0)
    grand = (nb / nb.sum()) @ beta[:len(levels)]                          # features
    resid = Y - (design @ beta).T
    var = (resid ** 2).mean(1)
    var[var <= 0] = 1e-8
    stand_mean = grand[:, None] + (cov @ beta[len(levels):]).T if cov.shape[1] else grand[:, None]
    Z = (Y - stand_mean) / np.sqrt(var)[:, None]
    gamma = np.column_stack([Z[:, bt == lv].mean(1) for lv in levels])     # features x batches
    delta = np.column_stack([Z[:, bt == lv].var(1, ddof=1) if (bt == lv).sum() > 1 else np.ones(len(Z))
                             for lv in levels])
    delta[delta <= 0] = 1e-8
    if eb:
        g_bar, t2 = gamma.mean(0), gamma.var(0, ddof=1)
        a_prior = np.array([(2 * d.var(ddof=1) + d.mean() ** 2) / d.var(ddof=1) if d.var(ddof=1) > 0 else 1.0
                            for d in delta.T])
        b_prior = np.array([(d.mean() * d.var(ddof=1) + d.mean() ** 3) / d.var(ddof=1) if d.var(ddof=1) > 0
                            else 1.0 for d in delta.T])
        g_star, d_star = gamma.copy(), delta.copy()
        for j, lv in enumerate(levels):
            zj = Z[:, bt == lv]
            n = zj.shape[1]
            g_old, d_old = gamma[:, j], delta[:, j]
            for _ in range(100):
                g_new = (t2[j] * n * gamma[:, j] + d_old * g_bar[j]) / (t2[j] * n + d_old) if t2[j] > 0 else g_old
                ssq = ((zj - g_new[:, None]) ** 2).sum(1)
                d_new = (b_prior[j] + 0.5 * ssq) / (n / 2 + a_prior[j] - 1)
                if np.max(np.abs(g_new - g_old) / (np.abs(g_old) + 1e-8)) < 1e-4 and \
                        np.max(np.abs(d_new - d_old) / (np.abs(d_old) + 1e-8)) < 1e-4:
                    g_old, d_old = g_new, d_new
                    break
                g_old, d_old = g_new, d_new
            g_star[:, j], d_star[:, j] = g_old, d_old
        gamma, delta = g_star, d_star
    out = Z.copy()
    for j, lv in enumerate(levels):
        m = bt == lv
        out[:, m] = (Z[:, m] - gamma[:, [j]]) / np.sqrt(delta[:, [j]])
    out = out * np.sqrt(var)[:, None] + stand_mean
    return pd.DataFrame(out.T, index=X.index, columns=X.columns)


def protected_in_every_batch(batch, protected) -> bool:
    """Every batch holds every level of the protected variable (e.g. healthy and patients): only then can ComBat
    tell batch from biology."""
    t = pd.crosstab(pd.Series(batch).astype(str).to_numpy(), pd.Series(protected).astype(str).to_numpy())
    return bool((t > 0).all().all())
