"""
added_value.py -- what two modalities measured on the same lesion explain of an outcome, alone, together and
beyond each other (for example stratum corneum ceramides and the skin microbiome).

QUESTION  Does block B (the microbiome) explain what block A (the ceramides) leaves unexplained of an outcome, and
          how much do the two share? Outcomes: local severity of the lesion, global severity of the visit, lesional
          against non-lesional skin of the same visit, and response (baseline lesion of responders against
          non-responders).
MODEL     Ridge regression (one penalty for all features of a block; the penalty is chosen by cross-validation inside
          the training patients, the value with the smallest prediction error: enough shrinkage for many features
          and few patients, no more). Features: centred log-ratio of the genera (microbiome) and of the ceramides
          (species or class shares: the amount on a tape strip varies, the composition counts), ln for other
          abundances; standardised in the training patients. Two blocks together: each block scaled to the same
          total variance, one penalty.
HONEST    Every prediction is out-of-fold: K folds of whole patients (a person in two studies is one), stratified by
          study, repeated. The outcome is standardised and the features centred within study, so a study's level
          (batch, or another severity score) is not something to predict.
PARTS     R2 = 1 - SSE / SS around the study mean, all out-of-fold. Unique A = R2(A+B) - R2(B), unique B = R2(A+B) -
          R2(A), shared = R2(A) + R2(B) - R2(A+B) (commonality analysis), each kept between zero and R2(A+B) and
          shared at most the smaller single R2 (out-of-fold R2 is noisy and can be negative). Two noisy read-outs
          of the same biology can each add to the other (the second averages out the first's measurement noise):
          'beyond' then says that, not that the second block measures other biology.
BEYOND    B beyond A: the out-of-fold residual of the outcome given A, explained (out-of-fold) by B with what A
          predicts of B removed first (cross-fitted, as in double/debiased machine learning). Without that second
          residual, B could 'explain' lipid signal that the shrunken A model left in the residual. The plain version
          (B on the residual) is shown too.
TESTS     Permutations of whole patients within study (a patient's visits and lesions move together); for
          lesional against non-lesional: the two labels of a visit swapped. B beyond A: the residual is permuted
          (Freedman-Lane), the cross-fitted B kept.
OVERLAP   Without an outcome: how much of B's variation A predicts out-of-fold, and of A's variation B
          (cross-validated redundancy), per site.
PICTURES  B's PCoA (Aitchison: Euclidean on the CLR values) computed from B alone; study, site and skin type are
          labels, never part of the matrix. The residual is a colour, with a fitted arrow. The constrained view: a
          partial redundancy analysis of B on the residual, with study, site and skin type partialled out; its first
          axis is the residual direction.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import integration as I
import response as RS

HEALTHY = "healthy"
OUTCOMES = {
    "local severity": "local severity of the lesion (lesional samples, every lesion of every visit)",
    "global severity": "global severity of the visit (most severe lesion of the visit)",
    "lesional vs non-lesional": "lesional against non-lesional skin of the same visit (paired)",
    "response": "baseline lesion of responders against non-responders",
}
BINARY = ("lesional vs non-lesional", "response")
MIN_PATIENTS = 8                      # per outcome, after matching
MIN_STUDY = 3                         # patients a study needs to take part
PREV_TAXA = 0.10                      # a genus enters when present in this share of the rows
PREV_ABUND = 0.30                     # a ceramide / metabolite enters when measured in this share of the rows
LAMBDAS = np.logspace(-3, 2, 16)      # x the largest eigenvalue of the training block


# =============================================================== features of one block
def block_features(ds, rows: pd.Index, ceramides: str = "species") -> pd.DataFrame:
    """The block's features for the given samples: CLR of genera (prevalence >= PREV_TAXA), CLR of ceramide species
    or class shares, ln of other abundances (measured in >= PREV_ABUND; not measured: half the smallest value)."""
    mat = ds.mat.loc[rows].astype(float)
    if ds.kind == "compositional" or ds.name == "ceramides":
        if ds.name == "ceramides" and ceramides == "classes":
            import ceramide_loader as CL
            cls = pd.Series({c: CL.parse_ceramide(c)["cer_class"] for c in mat.columns})
            cls = cls[cls.ne("unknown")]
            mat = mat[cls.index].T.groupby(cls.values).sum().T
        mat = mat.fillna(0).clip(lower=0)
        prev = PREV_TAXA if ds.kind == "compositional" else PREV_ABUND
        mat = mat.loc[:, (mat > 0).mean() >= prev]
        pos = mat.where(mat > 0)
        floor = (pos.min(axis=1) / 2).fillna(float(np.nanmin(pos.values)) / 2 if pos.notna().any().any() else 1.0)
        mat = mat.mask(mat.eq(0), floor, axis=0)
        ln = np.log(mat)
        return ln.sub(ln.mean(axis=1), axis=0)
    ln = np.log(mat.where(mat > 0))
    ln = ln.loc[:, ln.notna().mean() >= PREV_ABUND]
    return ln.apply(lambda c: c.fillna(c.min() - np.log(2)))


def _finite(X: pd.DataFrame) -> pd.DataFrame:
    """Columns without any spread, or with values that are not finite, left out."""
    X = X.replace([np.inf, -np.inf], np.nan)
    X = X.loc[:, X.notna().all() & (X.std() > 0)]
    return X


# =============================================================== matched rows per outcome
def _key(md: pd.DataFrame) -> pd.Series:
    tp = md["timepoint"].astype(object).where(md["timepoint"].notna(), "-").astype(str)
    les = I.lesion_tag(md).fillna("").astype(str)
    return md["study"].astype(str) + "|" + md["patient"].astype(str) + "|" + tp + "|" + md["site"].astype(str) + "|" + les


def match(ds_a, ds_b) -> tuple[pd.DataFrame, list]:
    """Samples of A and B of the same patient, visit, site and lesion. Returns a table indexed by the key with the
    sample of A ('a'), of B ('b') and the metadata (from B), and notes."""
    notes, parts = [], []
    for ds, col in ((ds_a, "a"), (ds_b, "b")):
        k = _key(ds.md)
        dup = k.duplicated()
        if dup.any():
            notes.append(f"{ds.label}: {int(dup.sum())} sample(s) on a patient, visit, site and lesion that already "
                         f"has one: the first is used.")
        parts.append(pd.Series(ds.md.index[~dup.values], index=k[~dup.values].values, name=col))
    t = pd.concat(parts, axis=1, join="inner")
    md = ds_b.md.loc[t["b"]]
    cols = [c for c in ("study", "patient", "person", "group", "site", "skin_type", "timepoint", "local_severity",
                        "global_severity") if c in md]
    meta = md[cols].set_axis(t.index)
    meta["lesion"] = I.lesion_tag(md).set_axis(t.index)
    # severity scores from A's metadata where B's has none (the same metadata, read for another file)
    md_a = ds_a.md.loc[t["a"]].set_axis(t.index)
    for c in ("local_severity", "global_severity"):
        if c not in meta:
            meta[c] = np.nan
        if c in md_a:
            meta[c] = pd.to_numeric(meta[c], errors="coerce").fillna(pd.to_numeric(md_a[c], errors="coerce"))
    return pd.concat([t, meta], axis=1), notes


def outcome_rows(m: pd.DataFrame, outcome: str, ds_a=None) -> tuple[pd.DataFrame, pd.Series, list]:
    """(rows, y, notes) of one outcome from the matched table. Patients only."""
    notes = []
    pat = m["group"].astype(str).str.strip().str.lower().ne(HEALTHY)
    site, les = m["site"].astype(str), m["lesion"].fillna("").astype(str)
    first = les.isin(("", "L1"))
    if outcome == "local severity":
        r = m[pat & site.eq("lesional")]
        y = pd.to_numeric(r["local_severity"], errors="coerce")
    elif outcome == "global severity":
        r = m[pat & site.eq("lesional") & first]
        y = pd.to_numeric(r["global_severity"], errors="coerce")
    elif outcome == "lesional vs non-lesional":
        r = m[pat & site.isin(("lesional", "non-lesional")) & first]
        pair = r["study"].astype(str) + "|" + r["patient"].astype(str) + "|" + r["timepoint"].astype(str)
        both = pair.map(r.groupby(pair.values)["site"].nunique()) == 2
        r = r[both.values].assign(pair=pair[both.values])
        y = (r["site"] == "lesional").astype(float)
    elif outcome == "response":
        table = RS.classify(ds_a.md) if ds_a is not None else pd.DataFrame()
        if table.empty:
            return m.iloc[0:0], pd.Series(dtype=float), ["no patient with a response (no rule, no later visit, or an "
                                                         "observational study)"]
        table = table[table["response"].isin(RS.RESPONDING + ("non-responder",))]
        base = table["baseline_visit"]
        r = m[pat & site.eq("lesional") & first]
        r = r[r["patient"].astype(str).map(base).eq(r["timepoint"].astype(str))]
        y = r["patient"].astype(str).map(table["response"]).isin(RS.RESPONDING).astype(float)
        notes.append("Partial responders are left out.")
    else:
        raise ValueError(outcome)
    ok = y.notna()
    r, y = r[ok], y[ok]
    n_pat = r.groupby("study")["patient"].nunique()
    small = n_pat[n_pat < MIN_STUDY].index
    if len(small):
        notes.append(f"Study {', '.join(map(str, small))} left out: fewer than {MIN_STUDY} patients.")
        keep = ~r["study"].isin(small)
        r, y = r[keep], y[keep]
    if outcome in BINARY and outcome != "lesional vs non-lesional" and y.nunique() < 2:
        return r.iloc[0:0], y.iloc[0:0], notes + ["only one response level"]
    return r, y, notes


# =============================================================== ridge with honest cross-validation
def _groups(rows: pd.DataFrame) -> np.ndarray:
    g = rows["person"] if "person" in rows else rows["patient"]
    return pd.factorize(g.astype(str))[0]


def folds(rows: pd.DataFrame, k: int, seed: int) -> np.ndarray:
    """Fold per row: whole persons, stratified by study."""
    rng = np.random.default_rng(seed)
    grp = _groups(rows)
    study = rows["study"].astype(str).values
    fold_of = {}
    offset = 0
    for s in sorted(set(study)):
        g = np.unique(grp[study == s])
        g = [x for x in rng.permutation(g) if x not in fold_of]
        for i, x in enumerate(g):
            fold_of[x] = (i + offset) % k
        offset += len(g)
    return np.array([fold_of[x] for x in grp])


def _standardise(tr: np.ndarray, te: np.ndarray):
    mu, sd = tr.mean(0), tr.std(0)
    sd[sd == 0] = 1.0
    return (tr - mu) / sd, (te - mu) / sd


def _blocks(Xs: list, tr, te):
    """Standardise every block on the training rows and give each the same total variance."""
    out_tr, out_te = [], []
    for X in Xs:
        a, b = _standardise(X[tr], X[te])
        w = np.sqrt(X.shape[1])
        out_tr.append(a / w)
        out_te.append(b / w)
    return np.hstack(out_tr), np.hstack(out_te)


def _svd(Xtr, Xte):
    U, s, Vt = np.linalg.svd(Xtr, full_matrices=False)
    return U, s, Xte @ Vt.T, Vt


def _pred(U, s, XV, y, lams):
    """Ridge predictions for every penalty (lams x the largest eigenvalue); y: n or n x q."""
    ym = y.mean(0)
    Uty = U.T @ (y - ym)
    s1 = s[0] ** 2 if len(s) else 1.0
    out = []
    for lam in lams * s1:
        d = s / (s ** 2 + lam)
        out.append(ym + XV @ (d[:, None] * Uty if Uty.ndim == 2 else d * Uty))
    return np.array(out)


class CV:
    """Repeated K-fold cross-validation of ridge regression on fixed blocks: the folds, the standardisation and
    the singular value decompositions are computed once, so that a permuted outcome costs only products.
    Folds: whole persons, stratified by study. Penalty: the smallest inner cross-validated error (inner folds of
    whole persons) among LAMBDAS."""

    def __init__(self, Xs: list, rows: pd.DataFrame, k: int = 5, repeats: int = 3, seed: int = 0, k_in: int = 4):
        grp = _groups(rows)
        self.plan = []
        for rep in range(repeats):
            f = folds(rows, k, seed + rep)
            parts = []
            for j in range(k):
                tr, te = np.where(f != j)[0], np.where(f == j)[0]
                if not len(te) or len(tr) < 4:
                    continue
                Xtr, Xte = _blocks(Xs, tr, te)
                U, s, XteV, Vt = _svd(Xtr, Xte)
                g = grp[tr]
                ug = np.unique(g)
                kin = min(k_in, len(ug))
                rng = np.random.default_rng(seed + 100 * rep + j)
                fo = dict(zip(rng.permutation(ug), np.arange(len(ug)) % kin))
                fi = np.array([fo[x] for x in g])
                inner = []
                for i in range(kin):
                    a, b = np.where(fi != i)[0], np.where(fi == i)[0]
                    if len(a) >= 3 and len(b):
                        Ui, si, XbV, _ = _svd(Xtr[a], Xtr[b])
                        inner.append((a, b, Ui, si, XbV))
                parts.append((tr, te, U, s, XteV, Vt, inner))
            self.plan.append(parts)

    def fit(self, y: np.ndarray, coefs: bool = False, repeats: int | None = None) -> dict:
        """Out-of-fold predictions of y (n or n x q) averaged over the repeats; R2 per repeat; the chosen penalty
        and effective degrees of freedom per fold; coefficients per fold (coefs=True)."""
        plan = self.plan if repeats is None else self.plan[:repeats]
        preds = np.zeros((len(plan),) + y.shape)
        r2s, lams, dfs, cf = [], [], [], []
        for r, parts in enumerate(plan):
            for tr, te, U, s, XteV, Vt, inner in parts:
                ytr = y[tr]
                err = np.zeros(len(LAMBDAS))
                for a, b, Ui, si, XbV in inner:
                    P = _pred(Ui, si, XbV, ytr[a], LAMBDAS)
                    err += ((P - ytr[b]) ** 2).reshape(len(LAMBDAS), -1).sum(1)
                lam = LAMBDAS[int(np.argmin(err))]
                preds[r][te] = _pred(U, s, XteV, ytr, np.array([lam]))[0]
                lams.append(lam)
                dfs.append(float(np.sum(s ** 2 / (s ** 2 + lam * s[0] ** 2))))
                if coefs:
                    ym = ytr.mean(0)
                    cf.append(Vt.T @ ((s / (s ** 2 + lam * s[0] ** 2)) * (U.T @ (ytr - ym))))
            r2s.append(r2(y, preds[r]))
        return {"pred": preds.mean(0), "r2": float(np.mean(r2s)), "r2_runs": r2s, "lambda": lams, "df": dfs,
                "coef": np.array(cf) if coefs else None}


def oof(Xs: list, y: np.ndarray, rows: pd.DataFrame, k: int = 5, repeats: int = 3, seed: int = 0,
        coefs: bool = False) -> dict:
    """CV(Xs, rows, k, repeats, seed).fit(y, coefs)."""
    return CV(Xs, rows, k, repeats, seed).fit(y, coefs)


def r2(y, pred) -> float:
    """1 - SSE / SS around zero (the outcome is centred within study, so zero is the study mean)."""
    ss = float(np.sum(np.asarray(y) ** 2))
    return 1 - float(np.sum((np.asarray(y) - np.asarray(pred)) ** 2)) / ss if ss > 0 else np.nan


def auc(y01, score) -> float:
    y01, score = np.asarray(y01), np.asarray(score)
    pos, neg = score[y01 == 1], score[y01 == 0]
    if not len(pos) or not len(neg):
        return np.nan
    from scipy.stats import rankdata
    r = rankdata(np.r_[pos, neg])
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


# =============================================================== preparation: within study, within pair
def prepare(Xa: pd.DataFrame, Xb: pd.DataFrame, y: pd.Series, rows: pd.DataFrame, outcome: str):
    """Arrays for the models: features centred within study (within the visit's pair for lesional vs
    non-lesional), the outcome standardised within study (continuous), centred within study (response) or
    centred within the pair (lesional vs non-lesional)."""
    if outcome == "lesional vs non-lesional":
        g = rows["pair"].astype(str).values
    else:
        g = rows["study"].astype(str).values
    A = Xa.values - Xa.groupby(g).transform("mean").values
    Bm = Xb.values - Xb.groupby(g).transform("mean").values
    yv = y.astype(float)
    yc = yv - yv.groupby(g).transform("mean")
    if outcome not in BINARY:
        sd = yv.groupby(g).transform("std").replace(0, np.nan).fillna(1.0)
        yc = yc / sd
    return A, Bm, yc.values


# =============================================================== permutations
def permuter(rows: pd.DataFrame, outcome: str, rng):
    """Whole patients within study (a patient's visits and lesions move together); lesional vs non-lesional: the
    labels of a visit's pair swapped."""
    if outcome == "lesional vs non-lesional":
        return I._within_patient_permuter(rows.assign(patient=rows["pair"]), rng)
    meta = rows[["patient", "study", "timepoint"]].copy()
    if "person" in rows:
        meta["person"] = rows["person"]
    meta["lesion"] = rows["lesion"]
    return I.make_unit_permuter(meta, within_study=True, rng=rng)


def perm_p(stat, y: np.ndarray, rows, outcome, n_perm: int, seed: int = 11) -> tuple[float, float]:
    """(observed statistic, permutation p) for stat(y) -> float, y permuted as `permuter` says."""
    obs = stat(y)
    if n_perm <= 0 or not np.isfinite(obs):
        return obs, np.nan
    perm = permuter(rows, outcome, np.random.default_rng(seed))
    hits = sum(stat(y[perm()]) >= obs - 1e-12 for _ in range(n_perm))
    return obs, (hits + 1) / (n_perm + 1)


# =============================================================== one outcome
def analyse(Xa: pd.DataFrame, Xb: pd.DataFrame, y: pd.Series, rows: pd.DataFrame, outcome: str, k: int = 5,
            repeats: int = 3, n_perm: int = 99, seed: int = 0) -> dict:
    """Everything for one outcome: R2 of A, B, A+B, the parts, B beyond A and A beyond B (cross-fitted and plain),
    permutation p values, out-of-fold predictions and residuals, coefficients with their sign stability."""
    A, B, yc = prepare(Xa, Xb, y, rows, outcome)
    cva, cvb, cvab = CV([A], rows, k, repeats, seed), CV([B], rows, k, repeats, seed), CV([A, B], rows, k, repeats, seed)
    fa, fb, fab = cva.fit(yc, coefs=True), cvb.fit(yc, coefs=True), cvab.fit(yc)
    ra, rb, rab = fa["r2"], fb["r2"], fab["r2"]
    out = {"outcome": outcome, "n rows": len(rows), "n patients": int(rows["patient"].nunique()),
           "studies": ", ".join(sorted(rows["study"].astype(str).unique())),
           "features A": Xa.shape[1], "features B": Xb.shape[1],
           "R2 A": ra, "R2 B": rb, "R2 A+B": rab,
           **parts(ra, rb, rab),
           "df A": float(np.median(fa["df"])), "df B": float(np.median(fb["df"]))}
    if outcome in BINARY:
        y01 = y.values
        out.update({"AUC A": auc(y01, fa["pred"]), "AUC B": auc(y01, fb["pred"]), "AUC A+B": auc(y01, fab["pred"])})
    # each block alone: one repeat, the same folds for the observed and the permuted outcome
    _, out["p A"] = perm_p(lambda yy: cva.fit(yy, repeats=1)["r2"], yc, rows, outcome, n_perm, seed + 1)
    _, out["p B"] = perm_p(lambda yy: cvb.fit(yy, repeats=1)["r2"], yc, rows, outcome, n_perm, seed + 2)
    # beyond: the residual of y given one block, explained by the other with what the first predicts of it removed
    beyond = {}
    for name, first_cv, f_first, second, second_cv in (("B beyond A", cva, fa, B, cvb),
                                                        ("A beyond B", cvb, fb, A, cva)):
        res = yc - f_first["pred"]
        second_res = second - first_cv.fit(second)["pred"]
        cvr = CV([second_res], rows, k, repeats, seed + 3)
        cross = cvr.fit(res, coefs=True)
        plain = second_cv.fit(res)
        _, p = perm_p(lambda rr: cvr.fit(rr, repeats=1)["r2"], res, rows, outcome, n_perm, seed + 4)
        beyond[name] = {"residual": res, "R2 cross-fitted": cross["r2"], "R2 plain": plain["r2"], "p": p,
                        "coef": cross["coef"]}
    for name, tag in (("B beyond A", "B beyond A"), ("A beyond B", "A beyond B")):
        out[f"R2 {tag}"] = beyond[name]["R2 cross-fitted"]
        out[f"R2 {tag} (plain)"] = beyond[name]["R2 plain"]
        out[f"p {tag}"] = beyond[name]["p"]
    detail = {"rows": rows, "y": y, "yc": yc, "pred A": fa["pred"], "pred B": fb["pred"], "pred A+B": fab["pred"],
              "beyond": beyond, "coef A": fa["coef"], "coef B": fb["coef"],
              "features A": list(Xa.columns), "features B": list(Xb.columns), "Xa": Xa, "Xb": Xb}
    return {"summary": out, "detail": detail}


def parts(ra: float, rb: float, rab: float) -> dict:
    """Commonality parts of R2(A), R2(B), R2(A+B), kept within what is possible: every part between zero and
    R2(A+B), shared at most the smaller single R2 (out-of-fold R2 can be negative or noisy)."""
    total = max(rab, 0.0)
    clip = lambda x, hi: float(min(max(x, 0.0), hi))
    return {"unique A": clip(rab - rb, total), "unique B": clip(rab - ra, total),
            "shared": clip(ra + rb - rab, min(max(ra, 0.0), max(rb, 0.0), total))}


def stability(coef: np.ndarray, names: list, top: int = 15) -> pd.DataFrame:
    """Mean standardised coefficient over the folds, and the share of folds with the same sign."""
    if coef is None or not len(coef):
        return pd.DataFrame(columns=["feature", "coefficient", "same sign"])
    m = coef.mean(0)
    same = (np.sign(coef) == np.sign(m)).mean(0)
    d = pd.DataFrame({"feature": names, "coefficient": m, "same sign": same})
    return d.reindex(d["coefficient"].abs().sort_values(ascending=False).index).head(top).reset_index(drop=True)


# =============================================================== overlap without an outcome
def redundancy(Xa: pd.DataFrame, Xb: pd.DataFrame, rows: pd.DataFrame, k: int = 5, repeats: int = 2,
               n_perm: int = 49, seed: int = 0) -> dict:
    """Share of B's variation that A predicts out-of-fold, and of A's that B predicts (features standardised,
    centred within study), with permutation p values (whole patients within study)."""
    g = rows["study"].astype(str).values
    A = Xa.values - Xa.groupby(g).transform("mean").values
    B = Xb.values - Xb.groupby(g).transform("mean").values
    A = A / np.where(A.std(0) > 0, A.std(0), 1)
    B = B / np.where(B.std(0) > 0, B.std(0), 1)
    out = {}
    for name, X, Y in (("B from A", A, B), ("A from B", B, A)):
        cv = CV([X], rows, k, repeats, seed)
        est = cv.fit(Y)["r2"]
        _, p = perm_p(lambda YY: cv.fit(YY, repeats=1)["r2"], Y, rows, "overlap", n_perm, seed + 5)
        out[name] = {"R2": est, "p": p}
    return out


# =============================================================== pictures of the residual in B
def pcoa_b(Xb: pd.DataFrame) -> tuple[pd.DataFrame, np.ndarray]:
    """PCoA of B alone (Aitchison = Euclidean on CLR, i.e. a PCA of the centred CLR values)."""
    C = Xb.values - Xb.values.mean(0)
    U, s, _ = np.linalg.svd(C, full_matrices=False)
    var = s ** 2 / np.sum(s ** 2)
    return pd.DataFrame(U[:, :2] * s[:2], index=Xb.index, columns=["PC1", "PC2"]), var[:2]


def arrow(coords: pd.DataFrame, res: np.ndarray, rows, outcome, n_perm=199, seed=3) -> dict:
    """The residual fitted on PC1 and PC2: direction (unit vector), R2 and permutation p (envfit)."""
    Z = (coords.values - coords.values.mean(0)) / coords.values.std(0)

    def stat(rr):
        beta, *_ = np.linalg.lstsq(Z, rr - rr.mean(), rcond=None)
        fit = Z @ beta
        return float(np.sum(fit ** 2) / np.sum((rr - rr.mean()) ** 2))
    obs, p = perm_p(stat, res, rows, outcome, n_perm, seed)
    beta, *_ = np.linalg.lstsq(Z, res - res.mean(), rcond=None)
    grad = beta / coords.values.std(0)                  # steepest increase of the fitted residual, PCoA units
    return {"direction": grad / (np.linalg.norm(grad) or 1), "R2": obs, "p": p}


def _dummies(rows: pd.DataFrame, cols=("study", "site", "skin_type")) -> np.ndarray:
    parts = [np.ones((len(rows), 1))]
    for c in cols:
        if c in rows and rows[c].astype(str).nunique() > 1:
            parts.append(pd.get_dummies(rows[c].astype(str), drop_first=True).values.astype(float))
    return np.hstack(parts)


def partial_rda(Xb: pd.DataFrame, res: np.ndarray, rows: pd.DataFrame, outcome: str, n_perm: int = 199,
                seed: int = 5) -> dict:
    """Partial redundancy analysis of B (CLR) on the residual, with study, site and skin type partialled out.
    Returns coords (constrained axis, first unconstrained axis), the share of B's (partialled) variation the
    residual explains, its permutation p, and the feature loadings of the constrained axis."""
    Z = _dummies(rows)
    H = Z @ np.linalg.pinv(Z)
    Y = Xb.values - H @ Xb.values
    r = res - H @ res
    total = float(np.sum(Y ** 2))

    def stat(rr):
        rr = rr - H @ rr
        b = Y.T @ rr
        return float((b @ b) / (rr @ rr) / total) if rr @ rr > 0 and total > 0 else 0.0
    obs, p = perm_p(stat, res, rows, outcome, n_perm, seed)
    b = Y.T @ r
    load = b / (np.linalg.norm(b) or 1)
    ax1 = Y @ load
    Yres = Y - np.outer(ax1, load)
    U, s, _ = np.linalg.svd(Yres, full_matrices=False)
    ax2 = U[:, 0] * s[0]
    coords = pd.DataFrame({"constrained": ax1, "unconstrained 1": ax2}, index=Xb.index)
    return {"coords": coords, "R2": obs, "p": p,
            "loadings": pd.Series(load, index=Xb.columns).sort_values(key=np.abs, ascending=False)}


def run(ds_a, ds_b, outcomes=None, ceramides: str = "species", k: int = 5, repeats: int = 3, n_perm: int = 99,
        seed: int = 0) -> dict:
    """All outcomes for blocks A and B. Returns {'summary': DataFrame, 'detail': {outcome: ...}, 'redundancy':
    {site: ...}, 'notes': [...]}"""
    m, notes = match(ds_a, ds_b)
    res = {"summary": [], "detail": {}, "redundancy": {}, "notes": list(notes)}
    for outcome in outcomes or list(OUTCOMES):
        rows, y, n = outcome_rows(m, outcome, ds_a)
        res["notes"] += [f"{outcome}: {x}" for x in n]
        if rows.empty or rows["patient"].nunique() < MIN_PATIENTS:
            res["notes"].append(f"{outcome}: fewer than {MIN_PATIENTS} patients with both modalities; left out.")
            continue
        Xa = _finite(block_features(ds_a, rows["a"], ceramides).set_axis(rows.index))
        Xb = _finite(block_features(ds_b, rows["b"], ceramides).set_axis(rows.index))
        if Xa.shape[1] < 2 or Xb.shape[1] < 2:
            res["notes"].append(f"{outcome}: fewer than two features measured in one of the blocks; left out.")
            continue
        r = analyse(Xa, Xb, y, rows, outcome, k, repeats, n_perm, seed)
        res["summary"].append(r["summary"])
        res["detail"][outcome] = r["detail"]
    for site in ("lesional", "non-lesional"):
        rows = m[m["site"].astype(str).eq(site)]
        if rows["patient"].nunique() < MIN_PATIENTS:
            continue
        Xa = _finite(block_features(ds_a, rows["a"], ceramides).set_axis(rows.index))
        Xb = _finite(block_features(ds_b, rows["b"], ceramides).set_axis(rows.index))
        if Xa.shape[1] < 2 or Xb.shape[1] < 2:
            continue
        res["redundancy"][site] = redundancy(Xa, Xb, rows, k, 2, min(n_perm, 49), seed)
    res["summary"] = pd.DataFrame(res["summary"])
    return res
