"""
overview.py -- what is loaded, at a glance (Data setup): study cards, a coverage matrix and a modality overlap.

    study_cards(datasets)       per study: disease, patients per group, timepoints and the modalities loaded
    coverage(datasets)          patients per study + group (rows) and modality (columns), with per-timepoint and
                                per-site detail for the hover text
    overlap(datasets)           per combination of modalities: the patients that have exactly that combination
    coverage_figure, overlap_figure   the two as plotly figures

The unit is the patient (study + patient number): a person in two studies counts once per study.
"""
from __future__ import annotations

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

import literature as LIT
import skin_engine as E

ORDER = ("skin", "gut", "ceramides", "energy")
SHORT = {"skin": "Skin", "gut": "Gut", "ceramides": "Ceramides", "energy": "Energy"}
# streamlit markdown colours of the modality chips; plotly colours of the studies in the overlap chart
CHIP = {"skin": "green", "gut": "violet", "ceramides": "orange", "energy": "blue"}
STUDY_COLORS = ["#1D9E75", "#7F77DD", "#D85A30", "#BA7517", "#378ADD", "#888780"]
DISEASE_LABEL = {"MF": "MF / CTCL", "psoriasis": "psoriasis"}


def samples(datasets: dict) -> pd.DataFrame:
    """One row per sample of every loaded dataset: modality, study, patient, group, site, timepoint."""
    rows = []
    for name in [n for n in ORDER if n in datasets] + [n for n in datasets if n not in ORDER]:
        md = datasets[name].md
        rows.append(pd.DataFrame({
            "modality": name, "study": md["study"].astype(str).values, "patient": md["patient"].astype(str).values,
            "group": md["group"].astype(object).where(md["group"].notna(), "unspecified").astype(str).values,
            "site": md["site"].astype(str).values,
            "timepoint": md["timepoint"].astype(object).where(md["timepoint"].notna(), "").astype(str).values}))
    cols = ["modality", "study", "patient", "group", "site", "timepoint"]
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=cols)


def _group_order(g: str):
    return (str(g).lower() == E.HEALTHY, str(g).lower())


def _tp_order(t: str):
    order = {t: i for i, t in enumerate(E.TIMEPOINT_ORDER)}
    return (order.get(t, len(order)), t)


def study_cards(datasets: dict) -> list:
    """Per study (sorted): {'study', 'disease', 'groups' {group: patients}, 'timepoints' [...], 'modalities' [...],
    'samples'}."""
    s = samples(datasets)
    cards = []
    for study, g in s.groupby("study", sort=True):
        groups = g.drop_duplicates("patient").groupby("group").size()
        groups = {k: int(groups[k]) for k in sorted(groups.index, key=_group_order)}
        diseases = [LIT.disease_of(k) for k in groups]
        disease = ", ".join(dict.fromkeys(DISEASE_LABEL.get(d, d) for d in diseases if d)) or \
            ", ".join(k for k in groups if k.lower() != E.HEALTHY) or "healthy volunteers"
        cards.append({"study": study, "disease": disease, "groups": groups,
                      "timepoints": sorted((t for t in g["timepoint"].unique() if t), key=_tp_order),
                      "modalities": [m for m in ORDER if m in set(g["modality"])] +
                                    sorted(set(g["modality"]) - set(ORDER)),
                      "samples": int(len(g))})
    return cards


def coverage(datasets: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(patients, hover): rows 'study · group', columns the modalities; patients with at least one sample, and a
    text per cell with the patients per timepoint and the sites."""
    s = samples(datasets)
    if s.empty:
        return pd.DataFrame(), pd.DataFrame()
    s["row"] = s["study"] + " · " + s["group"]
    rows = sorted(s["row"].unique(), key=lambda r: (r.split(" · ")[0], _group_order(r.split(" · ", 1)[1])))
    mods = [m for m in ORDER if m in set(s["modality"])] + sorted(set(s["modality"]) - set(ORDER))
    count = s.groupby(["row", "modality"])["patient"].nunique().unstack(fill_value=0).reindex(
        index=rows, columns=mods, fill_value=0)
    hover = pd.DataFrame("", index=rows, columns=mods)
    for (row, mod), g in s.groupby(["row", "modality"]):
        per_tp = g.groupby("timepoint")["patient"].nunique()
        tps = ", ".join(f"{t or 'no label'} {per_tp[t]}" for t in sorted(per_tp.index, key=_tp_order))
        sites = ", ".join(sorted(g["site"].unique()))
        hover.loc[row, mod] = (f"{row}<br>{SHORT.get(mod, mod)}: {g['patient'].nunique()} patients, "
                               f"{len(g)} samples<br>per timepoint: {tps}<br>sites: {sites}")
    return count, hover


def overlap(datasets: dict) -> pd.DataFrame:
    """Per combination of modalities (most patients first): 'modalities' (tuple), 'patients', and per study the
    number of patients ('study <n>' columns)."""
    s = samples(datasets)
    if s.empty:
        return pd.DataFrame(columns=["modalities", "patients"])
    order = {m: i for i, m in enumerate(ORDER)}
    per = s.groupby(["study", "patient"])["modality"].agg(
        lambda m: "+".join(sorted(set(m), key=lambda x: (order.get(x, len(order)), x)))).rename("key").reset_index()
    tab = per.groupby(["key", "study"]).size().unstack(fill_value=0)
    tab.columns = [f"study {c}" for c in tab.columns]
    tab.insert(0, "patients", tab.sum(axis=1))
    tab = tab.reset_index()
    tab.insert(0, "modalities", [tuple(k.split("+")) for k in tab["key"]])
    tab["size"] = [len(m) for m in tab["modalities"]]
    tab = tab.sort_values(["patients", "size"], ascending=[False, False], ignore_index=True)
    return tab.drop(columns=["key", "size"])


def coverage_figure(count: pd.DataFrame, hover: pd.DataFrame) -> go.Figure:
    z = count.values.astype(float)
    text = [[str(int(v)) if v else "–" for v in row] for row in z]
    fig = go.Figure(go.Heatmap(
        z=z, x=[SHORT.get(c, c) for c in count.columns], y=list(count.index), text=text, texttemplate="%{text}",
        customdata=hover.values, hovertemplate="%{customdata}<extra></extra>",
        colorscale=[[0, "#F1EFE8"], [0.0001, "#E1F5EE"], [1, "#1D9E75"]], showscale=False, xgap=3, ygap=3))
    fig.update_yaxes(autorange="reversed")
    fig.update_layout(height=60 + 34 * len(count), margin=dict(l=10, r=10, t=30, b=10),
                      title=dict(text="Patients per study, group and modality", font=dict(size=14)))
    return fig


def overlap_figure(tab: pd.DataFrame, modalities=None) -> go.Figure:
    """UpSet-style chart: bars = patients with exactly that combination (stacked per study), dots = the
    modalities in the combination."""
    modalities = list(modalities or [m for m in ORDER if any(m in c for c in tab["modalities"])])
    x = [" + ".join(SHORT.get(m, m) for m in c) for c in tab["modalities"]]
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True, row_heights=[0.62, 0.38], vertical_spacing=0.04)
    studies = [c for c in tab.columns if c.startswith("study ")]
    for i, c in enumerate(studies):
        fig.add_trace(go.Bar(x=x, y=tab[c], name=c.replace("study ", ""), marker_color=STUDY_COLORS[i % 6],
                             hovertemplate="%{x}<br>" + c + ": %{y} patients<extra></extra>"), row=1, col=1)
    fig.add_trace(go.Scatter(x=x, y=tab["patients"], mode="text", text=tab["patients"], textposition="top center",
                             showlegend=False, hoverinfo="skip"), row=1, col=1)
    for xi, combo in zip(x, tab["modalities"]):
        ys = [SHORT.get(m, m) for m in modalities if m in combo]
        fig.add_trace(go.Scatter(x=[xi] * len(ys), y=ys, mode="lines+markers", line=dict(color="#534AB7", width=2),
                                 marker=dict(size=11, color="#534AB7"), showlegend=False, hoverinfo="skip"),
                      row=2, col=1)
        off = [SHORT.get(m, m) for m in modalities if m not in combo]
        fig.add_trace(go.Scatter(x=[xi] * len(off), y=off, mode="markers", showlegend=False, hoverinfo="skip",
                                 marker=dict(size=11, color="#D3D1C7")), row=2, col=1)
    fig.update_layout(barmode="stack", height=420, margin=dict(l=10, r=10, t=30, b=10), legend_title_text="study",
                      title=dict(text="Patients per combination of modalities", font=dict(size=14)))
    fig.update_xaxes(showticklabels=False, row=2, col=1)
    fig.update_xaxes(showticklabels=False, row=1, col=1)
    fig.update_yaxes(title_text="patients", row=1, col=1)
    fig.update_yaxes(categoryorder="array", categoryarray=[SHORT.get(m, m) for m in modalities][::-1], row=2, col=1)
    return fig
