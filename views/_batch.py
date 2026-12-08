"""'Batch' tab of the single-modality pages: how much of the difference between the project's studies (and between
sequencing runs or plates, where the metadata has a batch column) is batch, and what the dashboard does about it
(batch.py). Uses every sample of the dataset; the sidebar filters do not apply."""
from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

import batch as B
import reference as RF
import skin_plots as P
from views import _cohort as CO
from views import _common as C

HOW = {"as measured": "as measured",
       "centred on each study's own controls": "centred on own controls",
       "ComBat (study; disease and site protected)": "ComBat"}

RULES = """
**What the dashboard does about batch**

- *Single-modality statistics* compare groups within a study by default (sidebar 'Studies: separate'); 'adjust'
  adds the study as a covariate and permutes within study.
- *Patients against healthy volunteers*: only the volunteers of the patients' own study (literature check,
  cross-disease, severity factor). A study without its own volunteers (2230) takes part through lesional against
  non-lesional skin of the same patients, which needs no volunteers and carries no batch.
- *Responders, severity correlations*: within study, combined over the studies (Stouffer, weighted by size).
- *Subtypes*: the association with study is shown; 'Centre within study' clusters without it.
- *Integrated analysis*: 'Adjust for study' (on by default with more than one study) permutes within study.
- *Public data*: only differences within a cohort are compared (tab 'Public data').
- *ComBat* is used for pictures only, and only where every study holds every group; otherwise it would remove the
  disease with the batch.
"""


def tab(ds, key: str):
    md = ds.md
    st.caption("Samples of different studies were taken, stored, extracted and measured at different times, often in "
               "different runs: part of every difference between studies is batch. This tab measures how much, and "
               "shows what is kept apart. Uses every sample of this dataset; the sidebar filters do not apply.")
    with st.expander("What the dashboard does about batch", expanded=False):
        st.markdown(RULES)

    st.subheader("Is anything confounded with a batch?")
    conf = B.confounding(md, batches=("study", "batch"), factors=("group", "timepoint", "site"))
    if conf.empty:
        st.caption("One study and no batch column (sequencing run, plate) with more than one value: nothing to check.")
    else:
        heat = conf.pivot_table(index="batch", columns="factor", values="Cramér's V")
        fig = px.imshow(heat, zmin=0, zmax=1, color_continuous_scale="OrRd", text_auto=".2f", aspect="auto",
                        template=P.TEMPLATE, height=120 + 60 * len(heat),
                        title="Cramér's V: 0 = independent of the batch, 1 = the same split")
        C.plot(fig, key=f"{key}_bt_conf")
        C.table(conf.round(2))
        st.caption("Study and disease group usually go together (each study has its own diseases): that is why "
                   "groups are compared within a study. A factor confounded with the sequencing run or plate inside "
                   "a study (column 'within studies') cannot be separated from it at all.")

    studies = md["study"].astype(str).nunique()
    if studies < 2 and not tabs_for(ds):
        st.info("Only one study in this dataset: there is no difference between studies to measure.")
        return
    values, pool = CO._pool(ds, f"{key}_bt")
    run = st.button("Measure the study effect", key=f"{key}_bt_run",
                    help="PERMANOVA on Euclidean distances of the analysis scale (CLR or ln); a few seconds.")
    state = f"{key}_bt_result"
    if run:
        X = _filled(values)
        D = B.euclidean(X)
        st.session_state[state] = {"effect": B.study_effect(X, md, D=D, n_perm=199),
                                   "bridge": B.bridge_distances(D, md),
                                   "features": B.batch_features(values, md), "pool": pool}
    res = st.session_state.get(state)
    if res is not None and res.get("pool") != pool:
        res = None
    if res is None:
        st.caption("Press the button to measure how much the study explains among healthy volunteers, among all "
                   "samples, and for persons who took part in two studies.")
    else:
        _effect(res, key)
    st.subheader("Ordination by study")
    _ordination(ds, values, key)


def _effect(res, key):
    eff = res["effect"]
    st.subheader("How much does the study explain?")
    if eff.empty:
        st.caption("Too few samples per study to measure.")
    else:
        bars = eff.dropna(subset=["R2"]).assign(label=lambda d: d["comparison"] + " (" + d["site"] + ")")
        if not bars.empty:
            fig = px.bar(bars, x="R2", y="label", orientation="h", template=P.TEMPLATE,
                         height=140 + 45 * len(bars), text=bars["p"].map(lambda p: f"p {p:.2g}"),
                         labels={"R2": "R² (share of the variation)", "label": ""},
                         title="Variation explained (PERMANOVA)")
            fig.update_layout(xaxis_range=[0, max(0.05, float(bars["R2"].max()) * 1.3)])
            C.plot(fig, key=f"{key}_bt_r2")
        C.table(eff.round(3))
        st.caption("Healthy volunteers of different studies should not differ: what the study explains among them "
                   "is batch (or who was recruited). Compare it with what the disease group explains within the "
                   "studies: a batch R² of the same size means a comparison across studies would be mostly batch.")
    br = res["bridge"]
    if not br.empty:
        st.subheader("Persons in two studies")
        fig = px.box(br, x="site", y="distance", color="pair", points="outliers", template=P.TEMPLATE, height=380,
                     title=f"{len(br.attrs.get('persons', []))} person(s) in two studies: distance between their "
                           f"samples of the two studies, against two persons within one study")
        C.plot(fig, key=f"{key}_bt_bridge")
        st.caption("Their measurements stay apart (different occasions); here they show how far one person moves "
                   "between studies (batch plus time) compared with how far two persons are apart.")
    feats = res["features"]
    if not feats.empty:
        st.subheader("Features that differ most between the studies' healthy volunteers")
        C.table(feats.assign(p=feats["p"].map(lambda p: f"{p:.2g}")).round(3))
        st.caption("Kruskal-Wallis over the studies, one value per volunteer. These features move most with the "
                   "batch: a difference between studies in them deserves the most doubt.")


def _filled(values: pd.DataFrame) -> pd.DataFrame:
    """Missing values (not detected, on a log scale) as half the smallest measured value; features measured in
    fewer than 20% of the samples left out."""
    v = values.loc[:, values.notna().mean() >= 0.2]
    return v.apply(lambda c: c.fillna(c.min() - np.log(2)) if c.notna().any() else c.fillna(0))


def _ordination(ds, values, key):
    samples = RF.samples_from_md(ds.md)
    if samples.empty:
        return
    c1, c2 = st.columns([2, 1])
    how = c1.radio("Show", list(HOW), horizontal=True, key=f"{key}_bt_how")
    o = RF.ordination(samples, values.loc[samples.index], HOW[how], max_per_cohort=400)
    if o["note"]:
        st.info(o["note"])
    coords = o["coords"]
    if coords.empty:
        return
    var = o["variance"]
    fig = px.scatter(coords, x="PC1", y="PC2", color="cohort", symbol="condition", hover_data=["site"],
                     template=P.TEMPLATE, height=460,
                     labels={"PC1": f"PC1 ({var[0]:.0%})", "PC2": f"PC2 ({var[1]:.0%})", "cohort": "study"},
                     title=f"PCA, {how}")
    fig.update_traces(marker=dict(size=7, opacity=0.75))
    C.plot(fig, key=f"{key}_bt_pca")
    if not o["r2"].empty:
        c2.write("")
        C.table(o["r2"].round(3).rename(columns={"variable": "explained by"}).replace(
            {"cohort (batch + who was sampled)": "study (batch + disease)"}))
    st.caption("As measured, studies separate by batch and by disease together. Centred on each study's own "
               "controls (healthy volunteers, or the patients' own non-lesional skin), what remains is each "
               "sample's difference from its own study's controls; studies that still separate then differ in "
               "disease, severity or site, not in batch.")


def tabs_for(ds) -> list:
    md = ds.md
    several = md["study"].astype(str).nunique() > 1
    has_batch = "batch" in md and md["batch"].astype(str).replace({"nan": "", "None": ""}).loc[
        lambda b: b.ne("")].nunique() > 1
    return ["Batch"] if several or has_batch else []
