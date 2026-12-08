"""'Batch & public data' page: the batch picture of every loaded dataset at a glance, and the public reference
(what is on the drive, its sources and licences). The details are on each modality page (tabs 'Batch' and
'Public data')."""
from __future__ import annotations

import pandas as pd
import plotly.express as px
import streamlit as st

import batch as B
import reference as RF
import skin_plots as P
from views import _batch as BV
from views import _common as C
from views import _reference as RV


def render():
    st.title("Batch & public data")
    bundle = st.session_state.get("bundle")
    t_batch, t_ref = st.tabs(["Batch effects in the project", "Public reference"])
    with t_batch:
        _batch(bundle)
    with t_ref:
        _reference(bundle)


def _batch(bundle):
    st.markdown(BV.RULES)
    if not bundle or not bundle.get("datasets"):
        st.info("Load data on the Data setup page first.")
        return
    datasets = bundle["datasets"]
    rows = []
    for name, ds in datasets.items():
        md = ds.md
        conf = B.confounding(md, batches=("study", "batch"), factors=("group", "timepoint", "site"))
        own_hv = md[md["group"].astype(str).str.lower().eq("healthy")].groupby("study")["patient"].nunique()
        studies = sorted(md["study"].astype(str).unique())
        rows.append({"dataset": ds.label, "studies": ", ".join(studies),
                     "studies with own healthy volunteers": ", ".join(s for s in studies if own_hv.get(s, 0) >= 3)
                     or "none",
                     "group ~ study (V)": _v(conf, "study", "group"), "timepoint ~ study (V)": _v(conf, "study",
                                                                                                "timepoint"),
                     "sequencing run / plate": _batches(md)})
    C.table(pd.DataFrame(rows).round(2))
    st.caption("V = Cramér's V (0 independent, 1 the same split). Study and disease group go together in this "
               "project, which is why groups are compared within a study. A study without its own healthy volunteers "
               "is compared through its patients' non-lesional skin.")
    if st.button("Measure the study effect in every dataset", key="br_run",
                 help="PERMANOVA per dataset on the analysis scale; can take a minute."):
        out = []
        prog = st.progress(0.0)
        for i, (name, ds) in enumerate(datasets.items()):
            if ds.md["study"].astype(str).nunique() > 1:
                X = BV._filled(ds.values)
                eff = B.study_effect(X, ds.md, n_perm=99)
                out.append(eff.assign(dataset=ds.label))
            prog.progress((i + 1) / len(datasets))
        st.session_state["br_effect"] = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
    eff = st.session_state.get("br_effect")
    if eff is not None and not eff.empty:
        bars = eff.dropna(subset=["R2"])
        fig = px.bar(bars, x="R2", y="dataset", color="comparison", barmode="group", orientation="h",
                     template=P.TEMPLATE, height=200 + 60 * bars["dataset"].nunique(),
                     labels={"R2": "R² (share of the variation)"},
                     title="What the study explains, against what the disease group explains within the studies")
        C.plot(fig, key="br_r2")
        C.table(eff[["dataset", "comparison", "site", "studies", "n", "R2", "p"]].round(3))


def _batches(md) -> str:
    if "batch" not in md:
        return "not in the metadata"
    b = md["batch"].astype(str).replace({"nan": "", "None": ""})
    n = b[b.ne("")].nunique()
    return f"{n} value(s), {b.ne('').mean():.0%} of the samples" if n else "not in the metadata"


def _v(conf, batch, factor):
    hit = conf[conf["batch"].eq(batch) & conf["factor"].eq(factor)]
    return float(hit["Cramér's V"].iloc[0]) if len(hit) else None


def _reference(bundle):
    f = RV.folder()
    if f is None:
        st.info(f"No folder {RF.FOLDER} found on the data drive. It is built outside myDRE from public archives with "
                f"reference/build_reference.py (see reference/README.md) and put next to the study folders through "
                f"the Z: drive, like other new data. It holds public data only.")
        return
    st.caption(f"Public reference: {f}")
    avail = RF.available(f)
    if not avail:
        st.warning("The folder has no modality subfolder with a samples.csv (skin_microbiome, gut_microbiome, "
                   "ceramides, metabolites).")
        return
    summary, sources = [], []
    for mod in avail:
        stamp = max((p.stat().st_mtime for p in (f / mod).iterdir() if p.is_file()), default=0.0)
        ref = RV._load(str(f), mod, stamp)
        for n in ref.notes:
            st.caption(f"⚠ {mod}: {n}")
        if ref.samples.empty:
            continue
        for cohort, g in ref.samples.groupby("cohort"):
            by = g.groupby(["condition", "site"])["person"].nunique()
            summary.append({"modality": mod, "cohort": cohort, "persons": g["person"].nunique(), "samples": len(g),
                            "conditions": "; ".join(f"{c} {s}: {n}" for (c, s), n in by.items()),
                            "platform": ", ".join(sorted(set(g["platform"].astype(str)) - {""})),
                            "features": int(ref.values.loc[g.index].notna().any().sum()),
                            "controls": RF.anchors(g.assign(ours=False)).get(cohort, (None, "none"))[1]})
        sources.append(ref.sources.assign(modality=mod))
    st.subheader("Cohorts")
    C.table(pd.DataFrame(summary))
    st.caption("'controls': what a cohort's effects and percentiles are anchored on. A cohort without controls of "
               "its own can only take part through lesional against non-lesional skin of the same persons.")
    if sources:
        st.subheader("Sources and licences")
        src = pd.concat(sources, ignore_index=True)
        C.table(src[["modality"] + [c for c in RF.SOURCE_COLUMNS if c in src.columns]])
        st.caption("Cite the sources when results that use them are shown or published; keep to each licence.")
    if bundle and bundle.get("datasets"):
        loaded = [v for m in avail for v in RF.MODALITIES[m] if v in bundle["datasets"]]
        if loaded:
            st.caption("Positioning of the project's data: tab 'Public data' on the pages "
                       + ", ".join(bundle["datasets"][v].label for v in loaded) + ".")
