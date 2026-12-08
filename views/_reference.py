"""'Public data' tab of the single-modality pages: the project's studies positioned in open research data
(reference.py). Only differences within a cohort are compared, so that batch stays out."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

import reference as RF
import skin_plots as P
from views import _common as C

OURS_COLOUR, PUBLIC_COLOUR, POOL_COLOUR = "#c0392b", "#5d6d7e", "#1f3a93"
ORD = {"as measured (shows the batch)": "as measured", "centred on each cohort's own controls": "centred on own controls",
       "ComBat (cohort; condition and site protected)": "ComBat"}
METHODS = """
**Why only differences within a cohort.** Every public cohort is its own batch: other lab, sampling, extraction,
primers or column, sequencer or mass spectrometer, bioinformatics and units. A raw value of one cohort cannot be set
next to a raw value of another; a difference *inside* a cohort (patients against its own healthy controls, or
lesional against non-lesional skin of the same persons) can, because the batch is the same on both sides and drops
out. The project's studies are cohorts in the same way: a study without its own healthy volunteers (2230) takes
part through lesional against non-lesional skin only.

**Effects.** Per cohort and feature, one value per person; Hedges' g (unpaired) or d_z (paired: lesional minus
non-lesional of the same person), with 95% CI. Standardised, so that cohorts measured on other scales or with other
spread can be compared. The public cohorts of one condition are pooled with a random-effects model
(DerSimonian-Laird); I² is the share of the spread that is real heterogeneity between cohorts.

**Verdict.** A project study is 'as in public data' when its effect lies within the 95% band of the public pool
(g ± 1.96 √(se² + se_pool²)), else 'same direction, stronger / weaker' or 'opposite'. Only the same condition is
compared; the similarity heatmap compares across conditions.

**Anchored percentiles.** Every sample as a percentile of its own cohort's controls (healthy volunteers; where a
cohort has none, its patients' non-lesional skin): 50 = like the cohort's controls, 95 = higher than 95% of them.
Rank-based, so units and platform do not matter (Gibbons et al. 2018, percentile normalisation).

**Ordination.** As measured, cohorts separate by batch (R² of cohort). Centred on each cohort's own controls,
what remains is every sample's difference from its own controls. ComBat (empirical Bayes) only where every cohort
holds every condition; otherwise it would remove the disease with the batch.

**Scales.** Microbiome: centred log-ratio over the genera both have (16S regions and shotgun detect genera
differently: a platform bias is a batch, which the within-cohort contrasts remove, as long as it hits patients and
controls alike). Ceramides: centred log-ratio of the class shares (no units). Metabolites: ln per metabolite.
"""


def folder() -> Path | None:
    """PUBLIC_REFERENCE on the data drive, else next to the manually chosen data, else in the demo folder."""
    for k in ("cfg_drive", "cfg_root", "demo_dir"):
        v = str(st.session_state.get(k, "") or "").strip()
        f = RF.find(v)
        if f is not None:
            return f
    return None


def modality_of(view_key: str) -> str | None:
    return next((m for m, views in RF.MODALITIES.items() if view_key in views), None)


@st.cache_data(show_spinner="Reading the public reference ...")
def _load(path: str, modality: str, stamp: float):
    return RF.load(Path(path), modality)


def reference_for(view_key: str):
    f = folder()
    mod = modality_of(view_key)
    if f is None or mod is None or mod not in RF.available(f):
        return f, mod, None
    stamp = max((p.stat().st_mtime for p in (f / mod).iterdir() if p.is_file()), default=0.0)
    return f, mod, _load(str(f), mod, stamp)


def tabs_for(ds) -> list:
    return ["Public data"] if modality_of(ds.name) else []


def tab(ds, key: str):
    f, mod, ref = reference_for(ds.name)
    st.caption("Where do the project's studies stand in open research data? Every public cohort is its own batch, so "
               "only differences within a cohort are compared (patients against their own controls, lesional "
               "against non-lesional skin of the same persons). Uses every sample of this dataset; the sidebar "
               "filters do not apply.")
    if ref is None:
        where = (f"{f / mod}" if f is not None else f"a folder {RF.FOLDER} on the data drive, next to the study "
                 f"folders")
        st.info(f"No public reference for this modality. It goes in {where} (samples.csv, values.csv, "
                "sources.csv), built outside myDRE with reference/build_reference.py from public archives (see "
                "reference/README.md) and brought in through the Z: drive like other new data. The demo data has a "
                "synthetic one.")
        return
    for n in ref.notes:
        st.caption(f"⚠ {n}")
    if ref.samples.empty:
        return
    rank = st.session_state.get("bundle", {}).get("rank", "genus")
    if RF.KIND[mod] == "microbiome" and str(rank) not in ("genus", "species"):
        st.info(f"The public reference is at genus level; load the microbiome at genus or species rank to compare "
                f"(now: {rank}).")
        return
    with st.expander("Methods", expanded=False):
        st.markdown(METHODS)
    c1, c2, c3 = st.columns([1.2, 1.6, 1])
    baseline = c3.checkbox("Baseline visit only", value=True, key=f"{key}_ref_base",
                           help="One visit per patient (the baseline, or every visit of a patient without one); "
                                "public cohorts are mostly sampled once.")
    samples, x, feats = RF.combined(ds, ref, baseline)
    if len(feats) == 0:
        st.warning("The public reference and this dataset share no features (check the names in values.csv).")
        return
    if RF.KIND[mod] != "microbiome" and RF.KIND[mod] != "ceramides":
        comps = [s for s in ("blood", "gut") if s in set(samples.loc[samples["ours"], "site"])
                 and s in set(samples.loc[~samples["ours"].astype(bool), "site"])]
        if comps:
            comp = c1.selectbox("Compartment", comps, key=f"{key}_ref_comp")
            keep = samples["site"].eq(comp)
            samples, x = samples[keep], x[keep]
    contrasts = RF.contrasts_for(samples)
    contrast = c1.selectbox("Contrast", contrasts, key=f"{key}_ref_contrast")
    conds = sorted(set(samples["condition"].dropna()) - {RF.HEALTHY})
    own = sorted(set(samples.loc[samples["ours"].astype(bool), "condition"]) - {RF.HEALTHY})
    chosen = c2.multiselect("Conditions", conds, default=conds, key=f"{key}_ref_conds",
                            help="The project's diseases: " + ", ".join(own))
    st.caption(f"{len(feats)} {ds.feature_label}s measured in both: " + ", ".join(map(str, feats[:30]))
               + (" ..." if len(feats) > 30 else ""))

    st.subheader("Cohorts")
    C.table(RF.coverage(samples, ref.sources))
    eff = RF.effects(samples, x, contrast, chosen)
    if eff.empty:
        st.info("No cohort has enough persons for this contrast (at least 3 per group).")
        return
    pooled = RF.pool(eff)
    pos = RF.position(eff, pooled)

    t_forest, t_pos, t_anch, t_sim, t_ord = st.tabs(["Effects per cohort", "Where the project stands",
                                                      "Anchored percentiles", "Similar cohorts", "Ordination"])
    with t_forest:
        order = (pooled.assign(a=pooled["g"].abs()).sort_values("a", ascending=False)["feature"].tolist()
                 if not pooled.empty else [])
        order += [f for f in eff.groupby("feature")["g"].apply(lambda g: g.abs().max()).sort_values(
            ascending=False).index if f not in order]
        feature = st.selectbox(ds.feature_label.capitalize(), order, key=f"{key}_ref_feat",
                               help="Ordered by the size of the pooled public effect.")
        C.plot(forest(eff, pooled, feature, contrast), key=f"{key}_ref_forest")
        st.caption("Each row: one cohort and condition, its effect with 95% CI (one value per person). Red: the "
                   "project's studies; grey: public cohorts; blue diamond: the public cohorts pooled "
                   "(random effects). Right of 0: higher in patients / lesional skin.")
    with t_pos:
        if pos.empty:
            st.info("No public cohort with the same condition and contrast as a project study.")
        else:
            counts = pos.groupby(["cohort", "condition", "verdict"]).size().unstack(fill_value=0)
            fig = px.bar(counts.reset_index().melt(id_vars=["cohort", "condition"], var_name="verdict",
                                                   value_name=f"{ds.feature_label}s"),
                         y="cohort", x=f"{ds.feature_label}s", color="verdict", orientation="h",
                         facet_row="condition", template=P.TEMPLATE, height=200 + 80 * len(counts),
                         color_discrete_map={"as in public data": "#27ae60", "same direction, stronger": "#f39c12",
                                             "same direction, weaker": "#f7dc6f",
                                             "opposite to public data": "#c0392b"},
                         title="The project's effects against the public pool")
            C.plot(fig, key=f"{key}_ref_verdicts")
            C.table(pos.sort_values(["verdict", "feature"]).round(2))
    with t_anch:
        feature_a = st.selectbox(ds.feature_label.capitalize(), order, key=f"{key}_ref_anch_feat")
        a = RF.anchored(samples, x, feature_a)
        if a.empty:
            st.info("No cohort has at least 5 controls to anchor on.")
        else:
            a = a[a["condition"].isin(chosen + [RF.HEALTHY])]
            a["group"] = a["condition"] + " · " + a["site"]
            fig = px.box(a, x="percentile", y="cohort", color="group", points="all", orientation="h",
                         template=P.TEMPLATE, height=200 + 60 * a["cohort"].nunique(), hover_data=["anchor"],
                         title=f"{feature_a}: percentile of each cohort's own controls")
            fig.update_traces(marker=dict(size=4, opacity=0.6), jitter=0.4)
            fig.add_vline(x=50, line_dash="dash", line_color="grey")
            fig.update_xaxes(range=[-2, 102])
            C.plot(fig, key=f"{key}_ref_anch")
            st.caption("50 = like the cohort's own controls. Anchored on healthy volunteers, or (marked in the hover) "
                       "on the patients' own non-lesional skin where a cohort has no volunteers.")
    with t_sim:
        sim = RF.similarity(eff)
        if sim.empty or sim.notna().sum().sum() <= len(sim):
            st.info(f"Too few shared {ds.feature_label}s (at least {RF.MIN_SHARED}) to compare effect profiles.")
        else:
            fig = px.imshow(sim, zmin=-1, zmax=1, color_continuous_scale="RdBu_r", text_auto=".2f", aspect="auto",
                            template=P.TEMPLATE, height=200 + 40 * len(sim),
                            title="Rank correlation of the effect profiles (g over the shared features)")
            C.plot(fig, key=f"{key}_ref_sim")
            st.caption("Two cohorts whose disease moves the same features the same way correlate positively, even "
                       "when their raw values cannot be compared. Diseases can be compared here too.")
    with t_ord:
        how = st.radio("Show", list(ORD), horizontal=True, key=f"{key}_ref_ord")
        sub = samples[samples["condition"].isin(chosen + [RF.HEALTHY])]
        o = RF.ordination(sub, x.loc[sub.index], ORD[how])
        if o["note"]:
            st.info(o["note"])
        if not o["coords"].empty:
            var = o["variance"]
            coords = o["coords"].assign(data=np.where(o["coords"]["ours"].astype(bool), RF.OURS, "public"))
            fig = px.scatter(coords, x="PC1", y="PC2", color="cohort", symbol="condition", hover_data=["site", "data"],
                             template=P.TEMPLATE, height=500,
                             labels={"PC1": f"PC1 ({var[0]:.0%})", "PC2": f"PC2 ({var[1]:.0%})"}, title=how)
            fig.update_traces(marker=dict(size=7, opacity=0.75))
            C.plot(fig, key=f"{key}_ref_pca")
            C.table(o["r2"].round(3))
            st.caption("R² of cohort large and of condition small: the picture shows batch. Centring on each "
                       "cohort's own controls removes the batch (and anything else in which the cohorts' controls "
                       "differ, like body site or age).")


def forest(eff: pd.DataFrame, pooled: pd.DataFrame, feature: str, contrast: str) -> go.Figure:
    e = eff[eff["feature"].eq(feature)].sort_values(["condition", "cohort"])
    rows, fig = [], go.Figure()
    for cond, g in e.groupby("condition", sort=True):          # per condition: public cohorts, their pool, ours
        for _, r in g[~g["ours"].astype(bool)].iterrows():
            rows.append((f"{r['cohort']} · {cond}", r, False))
        p = pooled[pooled["condition"].eq(cond) & pooled["feature"].eq(feature)]
        if len(p):
            rows.append((f"public pool · {cond} (k {int(p['k'].iloc[0])}, I² {p['I2'].iloc[0]:.0%})", p.iloc[0], True))
        for _, r in g[g["ours"].astype(bool)].iterrows():
            rows.append((f"{r['cohort']} · {cond}", r, False))
    labels = [r[0] for r in rows][::-1]
    for label, r, is_pool in rows:
        if is_pool:
            fig.add_trace(go.Scatter(x=[r["lo"], r["g"], r["hi"], r["g"], r["lo"]],
                                     y=[label] * 5, mode="lines", line=dict(color=POOL_COLOUR, width=6),
                                     showlegend=False, hoverinfo="skip"))
            fig.add_trace(go.Scatter(x=[r["g"]], y=[label], mode="markers", marker=dict(symbol="diamond", size=14,
                                     color=POOL_COLOUR), name="public pool", showlegend=False,
                                     hovertemplate=f"g %{{x:.2f}} [{r['lo']:.2f}, {r['hi']:.2f}], p {r['p']:.2g}"))
            continue
        colour = OURS_COLOUR if r["ours"] else PUBLIC_COLOUR
        fig.add_trace(go.Scatter(x=[r["g"]], y=[label], mode="markers", marker=dict(size=10, color=colour),
                                 error_x=dict(type="data", symmetric=False, array=[r["hi"] - r["g"]],
                                              arrayminus=[r["g"] - r["lo"]], color=colour),
                                 showlegend=False,
                                 hovertemplate=(f"g %{{x:.2f}} [{r['lo']:.2f}, {r['hi']:.2f}]<br>n {int(r['n a'])} vs "
                                                f"{int(r['n b'])}{' (pairs)' if r['paired'] else ''}<br>difference "
                                                f"{r['difference']:.2f}<extra></extra>")))
    fig.add_vline(x=0, line_color="black", line_width=1)
    fig.update_layout(template=P.TEMPLATE, height=140 + 34 * len(rows), title=f"{feature}: {contrast}",
                      xaxis_title="effect (Hedges' g; paired: d_z)", margin=dict(l=10),
                      yaxis=dict(categoryorder="array", categoryarray=labels))
    return fig
