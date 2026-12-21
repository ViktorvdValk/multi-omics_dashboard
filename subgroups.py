"""User-defined patient subgroups: saved from Subtypes clustering or lasso/box selection in scatter plots."""
from __future__ import annotations

import pandas as pd

CORE_META_COLUMNS = frozenset({
    "patient", "study", "group", "severity", "site", "timepoint", "lesion",
    "local_severity", "global_severity", "pasi", "skin_type", "body_site", "sample", "treatment",
})


def negative_label(name: str) -> str:
    """Default label for patients outside a named subgroup."""
    clean = str(name).strip()
    return f"not {clean}" if clean else "not selected"


def build_from_clusters(
    labels: pd.Series,
    selected_clusters: list[str] | None = None,
    name: str = "",
    negative_name: str = "",
    cluster_names: dict[str, str] | None = None,
) -> pd.Series:
    """Build a patient -> label Series from Subtypes cluster assignments.

    - When `selected_clusters` is None or empty: keeps all clusters (optionally renamed via `cluster_names`).
    - When `selected_clusters` is non-empty: merges the chosen cluster(s) into one subgroup (`name`) and labels
      all other patients in `labels` with `negative_name` (or `not <name>` when blank).
    """
    s = labels.astype(str)
    s.index = s.index.astype(str)
    if not selected_clusters:
        if cluster_names:
            return s.map(lambda c: str(cluster_names.get(c, c)).strip() or c)
        return s.map(lambda c: f"Cluster {c}" if c.isdigit() else c)
    chosen = {str(c) for c in selected_clusters}
    pos = str(name).strip() or ("Cluster " + "+".join(sorted(chosen)))
    neg = str(negative_name).strip() or negative_label(pos)
    return s.map(lambda c: pos if c in chosen else neg)


def build_from_selection(
    all_patients,
    selected_patients,
    name: str = "",
    negative_name: str = "",
) -> pd.Series:
    """Build a patient -> label Series from a lasso/box scatter-plot selection."""
    # dict.fromkeys keeps the first occurrence in order (pd.unique no longer takes a list in pandas 3)
    patients = pd.Index(list(dict.fromkeys(str(p) for p in all_patients if pd.notna(p))), dtype=object)
    chosen = {str(p) for p in selected_patients if pd.notna(p)}
    pos = str(name).strip() or "Selected"
    neg = str(negative_name).strip() or negative_label(pos)
    return pd.Series([pos if p in chosen else neg for p in patients], index=patients, dtype=object)


def apply_to_metadata(md: pd.DataFrame, custom_groups: dict[str, dict]) -> pd.DataFrame:
    """Return a copy of `md` with saved patient-level subgroups added as columns."""
    if not custom_groups or "patient" not in md:
        return md
    out = md.copy()
    pat = out["patient"].astype(str)
    for var_name, entry in custom_groups.items():
        if not var_name or var_name in CORE_META_COLUMNS:
            continue
        labels = entry.get("labels") if isinstance(entry, dict) else entry
        if isinstance(labels, pd.Series) and len(labels):
            out[var_name] = pat.map(labels.astype(str))
    return out


def extract_selected_patients(event, patient_order: list[str] | None = None) -> list[str]:
    """Extract unique patient ids from a Streamlit Plotly selection event."""
    if event is None:
        return []
    sel = getattr(event, "selection", None)
    if sel is None and isinstance(event, dict):
        sel = event.get("selection")
    if sel is None:
        return []
    points = getattr(sel, "points", None)
    if points is None and isinstance(sel, dict):
        points = sel.get("points", [])
    if not points:
        return []
    seen, out = set(), []
    for pt in points:
        if not isinstance(pt, dict):
            continue
        pid = None
        cd = pt.get("customdata")
        if isinstance(cd, (list, tuple)) and cd:
            pid = cd[0]
        elif cd is not None:
            pid = cd
        elif patient_order is not None:
            idx = pt.get("point_index", pt.get("pointIndex"))
            if isinstance(idx, int) and 0 <= idx < len(patient_order):
                pid = patient_order[idx]
        if pid is None and pt.get("hovertext") is not None:
            pid = pt.get("hovertext")
        if pid is not None:
            s = str(pid)
            if s not in seen:
                seen.add(s)
                out.append(s)
    return out
