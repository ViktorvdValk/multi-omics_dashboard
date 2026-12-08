"""
subtypes.py -- groups of patients with a similar molecular profile (candidate endotypes), unsupervised.

PATIENTS  one profile per patient: the mean of the patient's samples at one site and visit (lesional, baseline by
          default), on the analysis scale; features measured in at least 70% of the patients, missing values
          replaced by the feature's median. Features: the 25% most variable (at least 20, at most 500), centred.
          On the log scale features keep their own variance, so that the few features that differ between groups
          of patients weigh more than the many that only vary by noise (z-scoring every feature would give those
          as much weight; it is used for summary indices, whose units differ: scale=True).
CLUSTERS  k-means (k-means++ starts, 20 runs, the run with the lowest within-cluster sum of squares) on the first
          principal components (enough for 80% of the variance, at most 10), for k = 2 to 6; the silhouette width
          says how well separated the groups are (above 0.25: some structure; above 0.5: clear). The best k is
          chosen among the solutions whose smallest cluster has at least 3 patients: one or two patients are no
          subtype.
WHAT THEY ARE  per cluster the features most above / below the mean, and how clusters relate to study, disease,
          global severity, treatment and response (Kruskal-Wallis or chi-square). Clusters that follow the study
          can be batch: then centre within study (within_study=True) and see whether they remain. Exploratory: clusters always exist; whether they mean
          something has to be shown in another cohort (as for the atopic dermatitis serum clusters in the literature).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.cluster.vq import kmeans2
from scipy.spatial.distance import pdist, squareform
from scipy.stats import chi2_contingency, kruskal

import study_config as SC

MIN_PRESENT = 0.7
TOP_SHARE, MIN_FEATURES, MAX_FEATURES = 0.25, 20, 500
MIN_CLUSTER = 3
VARIANCE = 0.8
MAX_PCS = 10
N_INIT = 20


def patient_profiles(values: pd.DataFrame, md: pd.DataFrame, site: str = "lesional", timepoint: str = "baseline",
                     disease: str | None = None, scale: bool = False,
                     within_study: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(patients x the most variable features, centred (scale=True: z-scored); patient info: study, disease,
    global severity, treatment). within_study: every feature centred on its median within each study first, so
    that clusters cannot be the studies (batch); it also removes real differences between the studies' patients."""
    mask = md["site"].astype(str).eq(site)
    if timepoint:
        mask &= md["timepoint"].astype(object).where(md["timepoint"].notna(), "").astype(str).eq(timepoint)
    dis = md["group"].map(lambda g: SC.disease_of(g) if isinstance(g, str) else None)
    mask &= dis.notna() if disease is None else dis.eq(disease)
    if not mask.any():
        return pd.DataFrame(), pd.DataFrame()
    sel = md.loc[mask]
    v = values.loc[sel.index].groupby(sel["patient"].astype(str).values).mean()
    v = v.loc[:, v.notna().mean() >= MIN_PRESENT]
    v = v.fillna(v.median())
    if within_study:
        import batch as B
        v = B.centre_within(v, sel.groupby(sel["patient"].astype(str))["study"].first().astype(str).reindex(v.index))
    sd = v.std(ddof=0).replace(0, np.nan).dropna()
    if scale:
        z = (v[sd.index] - v[sd.index].mean()) / sd
    else:
        top = int(min(MAX_FEATURES, max(MIN_FEATURES, round(TOP_SHARE * len(sd)))))
        keep = sd.sort_values(ascending=False).index[:top]
        z = v[keep] - v[keep].mean()
    info = pd.DataFrame({
        "study": sel.groupby(sel["patient"].astype(str))["study"].first(),
        "disease": dis[mask].groupby(sel["patient"].astype(str)).first(),
        "global severity": pd.to_numeric(sel["global_severity"], errors="coerce").groupby(
            sel["patient"].astype(str)).median(),
        "treatment": (sel["treatment"].astype(object).where(sel["treatment"].notna(), "").astype(str)
                      if "treatment" in sel else pd.Series("", index=sel.index)).groupby(
            sel["patient"].astype(str)).agg(lambda g: "; ".join(dict.fromkeys(v for v in g if v)))}).reindex(z.index)
    return z, info


def pca(z: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray]:
    """Principal component scores and the share of variance per component."""
    X = z.to_numpy(float)
    X = X - X.mean(axis=0)
    U, S, _ = np.linalg.svd(X, full_matrices=False)
    var = S ** 2 / max((S ** 2).sum(), 1e-12)
    scores = pd.DataFrame(U * S, index=z.index, columns=[f"PC{i + 1}" for i in range(len(S))])
    return scores, var


def _kmeans(X: np.ndarray, k: int, seed: int) -> np.ndarray:
    best, best_ss = None, np.inf
    rng = np.random.default_rng(seed)
    for _ in range(N_INIT):
        centroids, labels = kmeans2(X, k, minit="++", seed=int(rng.integers(1 << 31)))
        if len(set(labels)) < k:
            continue
        ss = float(((X - centroids[labels]) ** 2).sum())
        if ss < best_ss:
            best, best_ss = labels, ss
    return best if best is not None else np.zeros(len(X), int)


def silhouette(X: np.ndarray, labels: np.ndarray) -> float:
    if len(set(labels)) < 2:
        return np.nan
    D = squareform(pdist(X))
    s = []
    for i in range(len(X)):
        own = labels == labels[i]
        if own.sum() < 2:
            s.append(0.0)
            continue
        a = D[i, own].sum() / (own.sum() - 1)
        b = min(D[i, labels == c].mean() for c in set(labels) if c != labels[i])
        s.append((b - a) / max(a, b) if max(a, b) > 0 else 0.0)
    return float(np.mean(s))


def cluster(z: pd.DataFrame, ks=range(2, 7), k: int | None = None, seed: int = 7) -> dict:
    """k-means on the leading principal components. Returns {'labels', 'k', 'silhouette' (table per k), 'scores',
    'variance', 'n_pc'}; k=None takes the k with the best silhouette among those whose smallest cluster has at
    least MIN_CLUSTER patients (if none has, the best of all)."""
    scores, var = pca(z)
    n_pc = int(min(MAX_PCS, max(2, np.searchsorted(np.cumsum(var), VARIANCE) + 1), scores.shape[1]))
    X = scores.iloc[:, :n_pc].to_numpy(float)
    table, fits = [], {}
    for kk in ks:
        if kk >= len(X):
            break
        lab = _kmeans(X, kk, seed)
        fits[kk] = lab
        table.append({"k": kk, "silhouette": silhouette(X, lab), "smallest cluster": int(np.bincount(lab).min())})
    table = pd.DataFrame(table)
    if table.empty:
        return {"labels": pd.Series(dtype=int), "k": None, "silhouette": table, "scores": scores, "variance": var}
    ok = table[table["smallest cluster"] >= MIN_CLUSTER]
    chosen = k if k in fits else int((ok if len(ok) else table).sort_values("silhouette").iloc[-1]["k"])
    labels = pd.Series(fits[chosen] + 1, index=z.index, name="cluster")
    return {"labels": labels, "k": chosen, "silhouette": table, "scores": scores, "variance": var, "n_pc": n_pc}


def cluster_features(z: pd.DataFrame, labels: pd.Series, top: int = 8) -> pd.DataFrame:
    """Per cluster the features most above and below the mean (mean z-score over the patients)."""
    sd = z.std(ddof=0).replace(0, np.nan)
    means = ((z - z.mean()) / sd).groupby(labels).mean()
    rows = []
    for c, m in means.iterrows():
        m = m.sort_values()
        rows.append({"cluster": c, "patients": int((labels == c).sum()),
                     "highest": ", ".join(f"{f} ({v:+.1f})" for f, v in m.iloc[::-1][:top].items()),
                     "lowest": ", ".join(f"{f} ({v:+.1f})" for f, v in m.iloc[:top].items())})
    return pd.DataFrame(rows)


def associations(labels: pd.Series, info: pd.DataFrame, response: pd.Series | None = None) -> pd.DataFrame:
    """How the clusters relate to study (batch: clusters that are the studies are no subtypes), disease, global
    severity, treatment and response."""
    rows = []
    sev = info["global severity"].reindex(labels.index)
    groups = [sev[labels == c].dropna() for c in sorted(labels.unique())]
    if sum(len(g) >= 2 for g in groups) >= 2:
        try:
            p = float(kruskal(*[g for g in groups if len(g)]).pvalue)
        except ValueError:
            p = np.nan
        rows.append({"variable": "global severity", "test": "Kruskal-Wallis", "p": p,
                     "summary": "; ".join(f"cluster {c}: median {g.median():.1f}" for c, g in
                                          zip(sorted(labels.unique()), groups) if len(g))})
    for name, var in (("study", info["study"].astype(str).reindex(labels.index) if "study" in info else None),
                      ("disease", info["disease"].reindex(labels.index)),
                      ("treatment", info["treatment"].reindex(labels.index) if "treatment" in info else None),
                      ("response", None if response is None else response.reindex(labels.index))):
        if var is None:
            continue
        var = var.replace("", np.nan).dropna()
        if var.nunique() < 2:
            continue
        tab = pd.crosstab(labels.reindex(var.index), var)
        try:
            p = float(chi2_contingency(tab)[1])
        except ValueError:
            p = np.nan
        rows.append({"variable": name, "test": "chi-square", "p": p,
                     "summary": "; ".join(f"cluster {c}: " + ", ".join(f"{k} {int(n)}" for k, n in r.items() if n)
                                          for c, r in tab.iterrows())})
    return pd.DataFrame(rows)
