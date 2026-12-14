"""Tabs shared by the single-modality pages for questions across patients: treatment response, cross-disease
comparison and subtypes. They use the whole dataset (all visits, all groups), not the sidebar's sample filters."""
from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

import crossdisease as CD
import response as RS
import skin_engine as E
import skin_plots as P
import study_config as SC
import subgroups as SG
import subtypes as ST
from views import _common as C

NOTE = ("Uses every sample of this dataset (all visits and groups); the sidebar filters do not apply. Exploratory: "
        "p and q values are descriptive, for small groups. Groups are compared within a study and the studies "
        "combined, so that a difference between studies (batch) does not pass for one between groups.")


def _pool(ds, key: str) -> tuple[pd.DataFrame, str]:
    """The values to analyse: the features (analysis scale) or the summary indices."""
    options = {f"{ds.feature_label.capitalize()}s": ds.values}
    if ds.derived is not None and ds.derived.shape[1]:
        options["Summary indices"] = ds.derived.reindex(ds.md.index).apply(pd.to_numeric, errors="coerce")
    name = st.radio("Variables", list(options), horizontal=True, key=f"{key}_pool")
    return options[name], name


def _sites(ds, prefer=("lesional",)) -> list:
    sites = [s for s in ds.sites if s != "healthy"]
    return sorted(sites, key=lambda s: (s not in prefer, sites.index(s)))


def _fmt(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for c in out.columns:
        if c in ("p", "q"):
            out[c] = out[c].map(lambda x: "" if pd.isna(x) else f"{x:.2g}")
        elif out[c].dtype.kind == "f":
            out[c] = out[c].round(3)
    return out


# =============================================================== response
def response_tab(ds, key: str):
    md = ds.md
    tps = [t for t in E.TIMEPOINT_ORDER if t in set(md["timepoint"].dropna()) and t not in ("screening", "baseline")]
    rules = {d: SC.response_rule(d) for d in SC.diseases()}
    st.caption("Response per patient from the global score at baseline and at a later visit; the rule per disease is "
               "set in studies.toml (" + "; ".join(f"{d}: {r.get('name')}" for d, r in rules.items() if r) + "). "
               + NOTE)
    skipped = RS.observational_studies(md)
    if skipped:
        st.caption(f"No response for study {', '.join(skipped)}: observational (no study treatment; studies.toml), "
                   "so a change of score is the natural course.")
    c1, c2, c3, c4 = st.columns(4)
    at = c1.selectbox("Response at", ["latest visit"] + tps, key=f"{key}_resp_at")
    table = RS.classify(md, None if at == "latest visit" else at)
    if table.empty or table["response"].isna().all():
        st.info("No response can be computed: it needs patients of a disease with a response rule and a global "
                "severity score at baseline and at a later visit, in a study that is not observational.")
        return
    treatments = sorted({t for t in table["treatment"] if t})
    if treatments:
        choice = c4.selectbox("Treatment", ["all treatments"] + treatments, key=f"{key}_resp_tr",
                              help="From the metadata's treatment column. Responders to different treatments can "
                                   "differ for that reason alone: compare within one treatment where you can.")
        if choice != "all treatments":
            table = table[table["treatment"].eq(choice)]
    C.table(RS.summary(table).reset_index())
    with st.expander("Response per patient"):
        C.table(_fmt(table.reset_index()))
    diseases = sorted(table.loc[table["response"].notna(), "disease"].unique())
    disease = c2.selectbox("Disease", ["all"] + diseases, key=f"{key}_resp_dis")
    site = c3.selectbox("Site", _sites(ds), key=f"{key}_resp_site")
    values, _ = _pool(ds, f"{key}_resp")
    how = st.radio("Compare responders and non-responders", ["at baseline (prediction)", "change from baseline"],
                   horizontal=True, key=f"{key}_resp_how")
    dis = None if disease == "all" else disease
    res = (RS.baseline_comparison(values, md, table, site, dis) if how.startswith("at baseline")
           else RS.change_comparison(values, md, table, site, dis))
    if res.empty or res["p"].isna().all():
        st.info("Too few responders or non-responders with samples at this site (at least 3 of each).")
        return
    st.caption("Responders = complete + responder; partial responders are left out. One value per patient; "
               "Mann-Whitney U, Benjamini-Hochberg q over the variables tested.")
    C.table(_fmt(res.head(40)))
    feat = st.selectbox("Show", list(res["feature"]), key=f"{key}_resp_feat")
    tp = md["timepoint"].astype(object).where(md["timepoint"].notna(), "").astype(str)
    pat = md["patient"].astype(str)
    keep = md["site"].astype(str).eq(site) & pat.isin(table.index[table["response"].notna()])
    if dis:
        keep &= pat.map(table["disease"]).eq(dis)
    d = pd.DataFrame({"patient": pat[keep], "visit": tp[keep], "value": values.loc[keep[keep].index, feat],
                      "response": pat[keep].map(table["response"])}).dropna(subset=["value"])
    d = d.groupby(["patient", "visit", "response"], as_index=False)["value"].mean()
    order = [t for t in E.TIMEPOINT_ORDER if t in set(d["visit"])]
    fig = px.line(d, x="visit", y="value", color="response", line_group="patient", markers=True,
                  category_orders={"visit": order, "response": list(RS.LEVELS)}, template=P.TEMPLATE, height=420,
                  title=f"{feat}: per patient over the visits ({site})")
    fig.update_traces(opacity=0.6)
    C.plot(fig, key=f"{key}_resp_fig")


# =============================================================== cross-disease
def crossdisease_tab(ds, key: str):
    st.caption("Each disease against healthy volunteers (baseline visit, one value per person): which variables are "
               "changed in several diseases (shared) and which in one (specific). " + NOTE)
    c1, c2 = st.columns(2)
    site = c1.selectbox("Patients' site", _sites(ds), key=f"{key}_cd_site")
    q = c2.select_slider("Significant at q", [0.01, 0.05, 0.1, 0.2], value=0.05, key=f"{key}_cd_q")
    values, _ = _pool(ds, f"{key}_cd")
    eff, notes = CD.disease_effects(values, ds.md, site)
    for n in notes:
        st.caption(n)
    if eff.empty or eff["disease"].nunique() < 1:
        st.info("Needs patients and at least three healthy volunteers with samples at a comparable site.")
        return
    cls = CD.classify_features(eff, q)
    counts = cls["pattern"].value_counts().rename_axis("pattern").reset_index(name="variables")
    C.table(counts)
    top = list(cls.loc[cls["n diseases"] > 0, "feature"][:40]) or list(cls["feature"][:40])
    m = CD.effect_matrix(eff, top)
    if not m.empty:
        lim = float(np.nanmax(np.abs(m.to_numpy()))) or 1.0
        fig = px.imshow(m, color_continuous_scale="RdBu_r", zmin=-lim, zmax=lim, aspect="auto", template=P.TEMPLATE,
                        height=max(320, 18 * len(m) + 120),
                        labels={"color": "effect"}, title="Effect vs healthy (difference of medians)")
        C.plot(fig, key=f"{key}_cd_heat")
    C.table(_fmt(cls.head(60)))


# =============================================================== subtypes
def subtypes_tab(ds, key: str):
    st.caption("Groups of patients with a similar profile (k-means on principal components of the 25% most "
               "variable features; silhouette width: above 0.25 some structure, above 0.5 clear; the best k has at "
               "least 3 patients per cluster). Clusters always exist; whether they mean something needs another "
               "cohort. " + NOTE)
    md = ds.md
    diseases = sorted({SC.disease_of(g) for g in md["group"].dropna().astype(str)} - {None})
    c1, c2, c3, c4 = st.columns(4)
    disease = c1.selectbox("Patients", ["all diseases"] + diseases, key=f"{key}_st_dis")
    site = c2.selectbox("Site", _sites(ds), key=f"{key}_st_site")
    visits = [t for t in E.TIMEPOINT_ORDER if t in set(md["timepoint"].dropna())]
    visit = c3.selectbox("Visit", visits or ["baseline"], key=f"{key}_st_visit")
    k = c4.selectbox("Clusters", ["best silhouette", 2, 3, 4, 5, 6], key=f"{key}_st_k")
    values, pool = _pool(ds, f"{key}_st")
    several = md.loc[md["group"].astype(str).str.lower().ne("healthy"), "study"].nunique() > 1
    within = st.checkbox("Centre within study", value=False, key=f"{key}_st_within", disabled=not several,
                         help="Every variable minus its median within each study before clustering: clusters can "
                              "then not be the studies (batch), but real differences between the studies' "
                              "patients (another disease, other severity) are removed too.")
    z, info = ST.patient_profiles(values, md, site, visit, None if disease == "all diseases" else disease,
                                  scale=pool == "Summary indices", within_study=within and several)
    if len(z) < 6 or z.shape[1] < 2:
        st.info("At least six patients with a profile at this site and visit are needed.")
        return
    res = ST.cluster(z, k=None if k == "best silhouette" else int(k))
    if res["k"] is None:
        st.info("Too few patients to cluster.")
        return
    C.table(_fmt(res["silhouette"]))
    labels = res["labels"]
    sc = res["scores"]
    pcs = res["variance"]
    plot = pd.DataFrame({"PC1": sc["PC1"], "PC2": sc["PC2"] if "PC2" in sc else 0.0,
                         "cluster": labels.astype(str), "disease": info["disease"].astype(str),
                         "patient": z.index.astype(str)})
    fig = px.scatter(plot, x="PC1", y="PC2", color="cluster", symbol="disease", hover_name="patient",
                     custom_data=["patient"], template=P.TEMPLATE, height=440,
                     labels={"PC1": f"PC1 ({pcs[0]:.0%})", "PC2": f"PC2 ({pcs[1]:.0%})" if len(pcs) > 1 else "PC2"},
                     title=f"{len(z)} patients, {res['k']} clusters (k-means on {res['n_pc']} PCs)")
    st.caption("Tip: use the box or lasso tool in the plot toolbar to select a custom subgroup of patients directly.")
    C.selectable_scatter(fig, plot["patient"].tolist(), key=f"{key}_st_pca", source=ds.name,
                         default_name=f"{ds.name}_lasso")

    with st.container(border=True):
        st.markdown("**Save clusters for reuse in other analyses**")
        cluster_ids = sorted(labels.astype(str).unique())
        s1, s2 = st.columns([2, 1])
        var_name = s1.text_input("Variable name", value=f"{ds.name}_subtypes", key=f"{key}_st_save_var")
        if s2.button("Save all clusters", key=f"{key}_st_save_all", type="primary"):
            saved_labels = SG.build_from_clusters(labels)
            saved = C.save_subgroup(var_name, saved_labels, source=ds.name,
                                    description=f"Subtypes ({res['k']} clusters, {site}, {visit})")
            st.success(f"Saved **{saved}** ({saved_labels.value_counts().to_dict()}). "
                       "Available in Compare by and Subset explorer.")
        st.caption("Or combine one or more clusters into a named subgroup (blank other-label defaults to 'not <name>'):")
        m1, m2, m3, m4 = st.columns([1.4, 1.3, 1.3, 1.0])
        chosen = m1.multiselect("Select cluster(s)", cluster_ids, key=f"{key}_st_pick")
        sub_name = m2.text_input("Subgroup label", value="", placeholder="e.g. high_ceramide", key=f"{key}_st_subname")
        neg_name = m3.text_input("Other label (optional)", value="", placeholder="defaults to 'not <label>'",
                                 key=f"{key}_st_negname")
        if m4.button("Save subgroup", key=f"{key}_st_save_sub", disabled=not chosen):
            saved_labels = SG.build_from_clusters(labels, selected_clusters=chosen, name=sub_name,
                                                  negative_name=neg_name)
            target_var = var_name if var_name.strip() != f"{ds.name}_subtypes" else (sub_name.strip() or f"{ds.name}_cluster_{'_'.join(chosen)}")
            saved = C.save_subgroup(target_var, saved_labels, source=ds.name,
                                    description=f"Clusters {chosen} ({site}, {visit})")
            st.success(f"Saved **{saved}** ({saved_labels.value_counts().to_dict()}). "
                       "Available in Compare by and Subset explorer.")

    C.table(ST.cluster_features(z, labels))
    resp = RS.classify(md)
    assoc = ST.associations(labels, info, resp["response"] if not resp.empty else None)
    C.table(_fmt(assoc))
    by_study = assoc[assoc["variable"].eq("study")]
    if not by_study.empty and by_study["p"].iloc[0] < 0.05 and not (within and several):
        st.warning("The clusters follow the study (p < 0.05): they can be batch. Tick 'Centre within study' and "
                   "see whether they remain.")


def tabs_for(ds) -> list:
    """The tab names this module adds (only those that can say something for this dataset)."""
    groups = {SC.disease_of(g) for g in ds.md["group"].dropna().astype(str)} - {None}
    healthy = ds.md["group"].astype(str).str.lower().eq("healthy").any()
    treated = {SC.disease_of(g) for g, s in zip(ds.md["group"].astype(str), ds.md["study"].astype(str))
               if not SC.observational(s)} - {None}          # observational studies get no response
    out = []
    if any(SC.response_rule(d) for d in treated) and ds.md["timepoint"].nunique() > 1:
        out.append("Response")
    if groups and healthy:
        out.append("Cross-disease")
    if groups:
        out.append("Subtypes")
    return out


def render_tab(name: str, ds, key: str):
    {"Response": response_tab, "Cross-disease": crossdisease_tab, "Subtypes": subtypes_tab}[name](ds, key)
