"""
signatures.py -- pathway scores from gene (or protein) levels, so findings stated for a pathway can be checked.

A score is the mean z-score (over the samples loaded) of the log values of the signature's genes that are present;
it needs at least half of them. The gene sets are a DRAFT: the genes the cited papers name for that pathway
(literature/skinergy.md), to be agreed with the team before results are reported. Gene symbols are matched without
case; for proteins (tape-strip Olink panels) the same symbols are used.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# name -> (genes, what it stands for, reference keys)
SIGNATURES = {
    "th2_score": (["IL13", "IL31", "CCL17", "CCL18", "CCL26"],
                  "type 2 inflammation (genes reduced by dupilumab)", "guttmanyassky2019"),
    "th17_score": (["IL17A", "IL17F", "IL23A", "IL36G", "DEFB4A"],
                   "IL-23 / IL-17 axis (reduced by IL-17A blockade; IL-36G, IL-17A/F in psoriasis tape strips)",
                   "krueger2019;he2021"),
    "th22_score": (["IL22", "S100A7", "S100A8", "S100A9", "S100A12"],
                   "Th22 / S100 activity", "guttmanyassky2019"),
    "th1_score": (["IFNG", "CXCL9", "CXCL10"], "Th1 (IFN-gamma, CXCL9 / CXCL10)", "he2021"),
    "ifn_score": (["IFI27", "IFI44L", "ISG15", "MX1", "RSAD2", "IFIT1"],
                  "type I interferon-stimulated genes (draft set: common ISGs)", "billi2022;martinez2022"),
    "bcell_score": (["MS4A1", "CD79A", "JCHAIN", "MZB1", "IGHG1"],
                    "B cells and plasma cells (draft set: common markers)", "gudjonsson2020;lowe2020"),
    "barrier_score": (["FLG", "LOR", "ELOVL3", "CLDN1"],
                      "epidermal differentiation, barrier and lipid metabolism (raised by dupilumab)",
                      "guttmanyassky2019"),
    "proliferation_score": (["KRT16", "MKI67"], "epidermal hyperplasia", "guttmanyassky2019"),
    "mastcell_score": (["TPSAB1", "CPA3", "KIT", "HDC"], "mast cells (draft set: common markers)", ""),
}
MIN_SHARE = 0.5


def _index(columns) -> dict:
    return {str(c).strip().upper(): c for c in columns}


def score(log_values: pd.DataFrame, genes) -> pd.Series | None:
    """Mean z-score of the genes present (None when fewer than half are present)."""
    idx = _index(log_values.columns)
    cols = [idx[g] for g in genes if g in idx]
    if len(cols) < max(1, int(np.ceil(MIN_SHARE * len(genes)))):
        return None
    v = log_values[cols]
    z = (v - v.mean()) / v.std(ddof=0).replace(0, np.nan)
    return z.mean(axis=1, skipna=True)


def scores(log_values: pd.DataFrame) -> pd.DataFrame:
    """Every signature that can be computed from these features (samples x signatures)."""
    out = {name: score(log_values, genes) for name, (genes, _, _) in SIGNATURES.items()}
    return pd.DataFrame({k: v for k, v in out.items() if v is not None}, index=log_values.index)


def table() -> pd.DataFrame:
    """The signatures, for the docs and the page."""
    return pd.DataFrame([{"signature": k, "genes": ", ".join(g), "stands for": what, "refs": refs}
                         for k, (g, what, refs) in SIGNATURES.items()])
