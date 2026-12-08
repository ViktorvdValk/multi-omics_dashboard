"""Page 'Overlap & added value': what two modalities of the same lesion (default: ceramides and the skin microbiome)
explain of local severity, global severity, lesional against non-lesional skin and response, alone, together and
beyond each other (added_value.py)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

import added_value as AV
import skin_plots as P
from views import _common as C

COLOURS = {"unique A": "#2e86c1", "shared": "#8e7cc3", "unique B": "#d35400"}
METHODS = """
**Question.** Does the second block explain what the first leaves unexplained of an outcome, and how much do the two
share? Every outcome is analysed for patients only, on samples of the same patient, visit, site and lesion in both
blocks.

**Model.** Ridge regression per block: one penalty for all features of a block, chosen inside the training patients
by cross-validation (the penalty with the smallest prediction error: enough shrinkage for many features and few
patients, no more than the data ask for). The table gives the effective degrees of freedom it leaves. Features:
centred log-ratio of genera and of ceramides (species or class shares: the amount on a tape strip varies, the
composition counts), ln of other abundances; standardised. Two blocks together: each scaled to the same total
variance.

**Honest numbers.** Every prediction is out-of-fold: folds of whole patients, stratified by study, repeated. The
outcome is standardised within study and the features are centred within study, so a study's level (batch, another
severity score) is not predicted. Lesional against non-lesional: within the visit's pair. R² = 1 − SSE / SS around
the study mean; it can be negative (worse than the study mean).

**Parts (commonality).** unique A = R²(A+B) − R²(B), unique B = R²(A+B) − R²(A), shared = R²(A) + R²(B) − R²(A+B).
Shared is what either block explains on its own: the information the ceramides and the microbiome have in common
about the outcome. Each part is kept between zero and R²(A+B), shared at most the smaller single R², because
out-of-fold R² is noisy and can be negative.

**Reading 'beyond'.** If both blocks are noisy read-outs of the same biology, the second can add to the first by
averaging out its measurement noise. Added value then means "more information about the outcome", not necessarily
"other biology"; the features tab and the constrained view show which features carry it.

**Beyond.** The out-of-fold residual of the outcome given the first block, explained out-of-fold by the second block
after removing what the first block predicts of the second (cross-fitted, as in double/debiased machine
learning). Without that step the second block can 'explain' signal of the first that the shrunken model left in the
residual. The plain version (second block on the residual) is in the table too.

**Tests.** Permutations of whole patients within study (a patient's visits and lesions stay together); lesional
against non-lesional: the two labels of a visit swapped. Beyond: the residual is permuted (Freedman–Lane).

**Pictures.** The PCoA is computed from the second block alone (Aitchison distance: Euclidean on the CLR values).
Study, site and skin type are labels (symbols, hover), never part of the matrix; they still shape the picture,
because the microbiome itself differs between them. The constrained view removes them: a partial redundancy
analysis of the block on the residual with study, site and skin type partialled out. Its first axis is the residual
direction.
"""


def _names(datasets):
    return [n for n, ds in datasets.items() if "lesional" in set(ds.md["site"])]


def render():
    st.title("Overlap & added value")
    datasets = st.session_state.get("bundle", {}).get("datasets", {})
    names = _names(datasets)
    if len(names) < 2:
        st.info("Load at least two modalities with lesional samples (for example ceramides and the skin microbiome) "
                "in **Data setup**.")
        return
    st.caption("What two modalities of the same lesion explain of an outcome, alone, together and beyond each other. "
               "Uses every patient sample of both datasets; the sidebar filters do not apply.")
    with st.expander("Methods", expanded=False):
        st.markdown(METHODS)
    label = lambda n: datasets[n].label
    c1, c2, c3 = st.columns([1.2, 1.2, 1])
    a = c1.selectbox("First block (A)", names, index=names.index("ceramides") if "ceramides" in names else 0,
                     format_func=label, key="ov_a")
    rest = [n for n in names if n != a]
    b = c2.selectbox("Second block (B)", rest, index=rest.index("skin") if "skin" in rest else 0,
                     format_func=label, key="ov_b")
    cer = "species"
    if "ceramides" in (a, b):
        cer = c3.radio("Ceramides as", ["species", "classes"], key="ov_cer",
                       help="species: every ceramide species (heavily penalised); classes: the class shares.")
    outcomes = st.multiselect("Outcomes", list(AV.OUTCOMES), default=list(AV.OUTCOMES), key="ov_outcomes",
                              format_func=lambda o: f"{o}: {AV.OUTCOMES[o]}")
    with st.expander("Settings", expanded=False):
        s1, s2, s3 = st.columns(3)
        k = s1.number_input("Folds", 3, 10, 5, key="ov_k")
        repeats = s2.number_input("Repeats of the cross-validation", 1, 20, 3, key="ov_rep")
        n_perm = s3.number_input("Permutations", 0, 999, 99, step=50, key="ov_perm")
    params = (a, b, cer, tuple(outcomes), int(k), int(repeats), int(n_perm), id(datasets))
    if st.button("Run", key="ov_run", type="primary"):
        with st.spinner("Cross-validating and permuting ..."):
            st.session_state["ov_result"] = {"params": params,
                                             "res": AV.run(datasets[a], datasets[b], outcomes, cer, int(k),
                                                           int(repeats), int(n_perm))}
    stored = st.session_state.get("ov_result")
    if not stored or stored["params"] != params:
        st.caption("Press Run (it takes from seconds to a minute, depending on the permutations).")
        return
    res = stored["res"]
    la, lb = label(a), label(b)
    for n in res["notes"]:
        st.caption(f"⚠ {n}")
    summ = res["summary"]
    if summ.empty:
        st.info("No outcome has enough patients with both modalities.")
        return
    st.subheader("What each block explains, and what they share")
    C.plot(parts_figure(summ, la, lb), key="ov_parts")
    C.table(summary_table(summ, la, lb))
    st.caption(f"Shared: what {la} and {lb} each explain on their own, the information they have in common about the "
               f"outcome. 'beyond': the residual after the first block, explained by the second with what the first "
               f"predicts of it removed (in % of the residual). p: permutations of whole patients within study.")
    if res["redundancy"]:
        st.subheader("Overlap without an outcome")
        C.plot(redundancy_figure(res["redundancy"], la, lb), key="ov_red")
        st.caption(f"Out-of-fold R² of one block's (standardised) features predicted from the other, all samples of "
                   f"both blocks at that site, within study. How much of the variation of {lb} the {la} carry, and "
                   f"the other way round, whatever the outcome.")
    st.subheader("One outcome in detail")
    d1, d2 = st.columns([1.2, 1.5])
    outcome = d1.selectbox("Outcome", list(res["detail"]), key="ov_detail")
    order = d2.radio("Order", [f"{la} first, {lb} explains the rest", f"{lb} first, {la} explains the rest"],
                     key="ov_order", horizontal=True)
    first_a = order.startswith(la)
    det = res["detail"][outcome]
    _detail(det, outcome, la, lb, first_a)


def parts_figure(summ: pd.DataFrame, la: str, lb: str) -> go.Figure:
    long = summ.melt(id_vars="outcome", value_vars=["unique A", "shared", "unique B"], var_name="part",
                     value_name="R²")
    names = {"unique A": f"only {la}", "shared": "shared", "unique B": f"only {lb}"}
    fig = go.Figure()
    for part in ("unique A", "shared", "unique B"):
        d = long[long["part"].eq(part)]
        fig.add_trace(go.Bar(y=d["outcome"], x=d["R²"], orientation="h", name=names[part],
                             marker_color=COLOURS[part], hovertemplate="%{y}: %{x:.2f}<extra>" + names[part] + "</extra>"))
    fig.add_trace(go.Scatter(y=summ["outcome"], x=summ["R2 A+B"].clip(lower=0), mode="markers", name="R² both",
                             marker=dict(symbol="line-ns-open", size=22, color="black", line=dict(width=2)),
                             hovertemplate="%{y}: R² both %{x:.2f}<extra></extra>"))
    fig.update_layout(barmode="stack", template=P.TEMPLATE, height=140 + 60 * len(summ),
                      xaxis_title="out-of-fold R² (share of the within-study variation)",
                      title=f"{la} and {lb}: unique and shared parts",
                      legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0), margin=dict(t=90))
    return fig


def _p(x):
    return "" if pd.isna(x) else f"{x:.3f}" if x >= 0.001 else "<0.001"


def summary_table(summ: pd.DataFrame, la: str, lb: str) -> pd.DataFrame:
    t = pd.DataFrame({
        "outcome": summ["outcome"], "patients": summ["n patients"], "samples": summ["n rows"],
        "studies": summ["studies"],
        f"R² {la}": summ["R2 A"].round(3), f"p {la}": summ["p A"].map(_p),
        f"R² {lb}": summ["R2 B"].round(3), f"p {lb}": summ["p B"].map(_p),
        "R² both": summ["R2 A+B"].round(3),
        f"only {la}": summ["unique A"].round(3), "shared": summ["shared"].round(3),
        f"only {lb}": summ["unique B"].round(3),
        f"{lb} beyond {la}": summ["R2 B beyond A"].round(3), f"p ({lb} beyond)": summ["p B beyond A"].map(_p),
        f"{lb} beyond {la}, plain": summ["R2 B beyond A (plain)"].round(3),
        f"{la} beyond {lb}": summ["R2 A beyond B"].round(3), f"p ({la} beyond)": summ["p A beyond B"].map(_p),
        f"features {la}": summ["features A"], f"df {la}": summ["df A"].round(1),
        f"features {lb}": summ["features B"], f"df {lb}": summ["df B"].round(1)})
    if "AUC A+B" in summ:
        t.insert(4, "AUC both", summ["AUC A+B"].round(2))
    return t


def redundancy_figure(red: dict, la: str, lb: str) -> go.Figure:
    rows = []
    for site, d in red.items():
        rows.append({"site": site, "direction": f"{lb} predicted from {la}", "R²": d["B from A"]["R2"],
                     "p": d["B from A"]["p"]})
        rows.append({"site": site, "direction": f"{la} predicted from {lb}", "R²": d["A from B"]["R2"],
                     "p": d["A from B"]["p"]})
    df = pd.DataFrame(rows)
    fig = px.bar(df, x="site", y="R²", color="direction", barmode="group", template=P.TEMPLATE, height=360,
                 text=df["p"].map(lambda p: f"p {_p(p)}"),
                 color_discrete_sequence=[COLOURS["unique B"], COLOURS["unique A"]],
                 labels={"R²": "out-of-fold R² of the features"})
    fig.add_hline(y=0, line_color="grey")
    return fig


def _detail(det, outcome, la, lb, first_a: bool):
    rows = det["rows"]
    first, second = (la, lb) if first_a else (lb, la)
    key = "B beyond A" if first_a else "A beyond B"
    res = det["beyond"][key]["residual"]
    X2 = det["Xb"] if first_a else det["Xa"]
    names2 = det["features B"] if first_a else det["features A"]
    t1, t2, t3, t4 = st.tabs(["Observed and predicted", f"Residual on the {second} PCoA",
                              "Constrained by the residual", "Features"])
    with t1:
        C.plot(predicted_figure(det, outcome, la, lb), key="ov_pred")
        st.caption("Out-of-fold predictions (each patient predicted by models that never saw that patient), on the "
                   "within-study scale of the outcome.")
    with t2:
        lab = st.radio("Symbols", [c for c in ("study", "site", "skin_type", "timepoint") if c in rows
                                   and rows[c].notna().any()], horizontal=True, key="ov_sym",
                       help="Labels only: the PCoA is computed from the block's values alone.")
        coords, var = AV.pcoa_b(X2)
        arr = AV.arrow(coords, res, rows, outcome)
        C.plot(residual_pcoa_figure(coords, var, res, rows, lab, arr, first, second), key="ov_pcoa")
        st.caption(f"PCoA of {second} alone (Aitchison). Colour: what {first} leaves unexplained of {outcome} "
                   f"(out-of-fold residual; red = higher than {first} predicts). Arrow: the residual fitted on the "
                   f"two axes, R² {arr['R2']:.2f}, p {_p(arr['p'])} (whole patients permuted within study). The "
                   f"first axes show {second}'s largest differences, which need not be the residual's direction: "
                   f"the next tab looks along that direction.")
    with t3:
        rda = AV.partial_rda(X2, res, rows, outcome)
        C.plot(rda_figure(rda, res, rows, first, second), key="ov_rda")
        st.caption(f"Partial redundancy analysis of {second} on the residual, with study, site and skin type "
                   f"partialled out. The residual explains {rda['R2']:.1%} of {second}'s remaining variation, p "
                   f"{_p(rda['p'])}. x: the direction in {second} most aligned with the residual; y: the largest "
                   f"remaining difference.")
        top = rda["loadings"].head(15)
        fig = px.bar(x=top.values[::-1], y=[str(i) for i in top.index[::-1]], orientation="h", template=P.TEMPLATE,
                     height=180 + 22 * len(top), labels={"x": "loading on the residual axis", "y": ""},
                     title=f"{second}: features along the residual axis")
        C.plot(fig, key="ov_rda_load")
    with t4:
        c1, c2 = st.columns(2)
        coef_first = det["coef A"] if first_a else det["coef B"]
        names1 = det["features A"] if first_a else det["features B"]
        with c1:
            C.plot(coef_figure(AV.stability(coef_first, names1), f"{first}: predicting {outcome}"), key="ov_coef1")
        with c2:
            C.plot(coef_figure(AV.stability(det["beyond"][key]["coef"], names2),
                               f"{second}: explaining what {first} leaves"), key="ov_coef2")
        st.caption("Mean standardised ridge coefficient over the folds and repeats; colour: the share of folds with "
                   "the same sign (1 = always). Ridge keeps every feature, so read these as directions, not as a "
                   "selection.")


def predicted_figure(det, outcome, la, lb) -> go.Figure:
    rows = det["rows"]
    df = pd.concat([pd.DataFrame({"observed": det["yc"], "predicted": det[f"pred {m}"], "model": name,
                                  "study": rows["study"].astype(str).values,
                                  "class": det["y"].values})
                    for m, name in (("A", la), ("B", lb), ("A+B", f"{la} + {lb}"))])
    if outcome in AV.BINARY:
        lab = {1.0: "lesional" if outcome.startswith("lesional") else "responder",
               0.0: "non-lesional" if outcome.startswith("lesional") else "non-responder"}
        df["class"] = df["class"].map(lab)
        fig = px.box(df, x="model", y="predicted", color="class", points="all", template=P.TEMPLATE, height=420,
                     labels={"predicted": "out-of-fold score"})
    else:
        fig = px.scatter(df, x="observed", y="predicted", color="study", facet_col="model", template=P.TEMPLATE,
                         height=380, labels={"observed": f"{outcome} (within study, sd units)",
                                             "predicted": "out-of-fold prediction"})
        fig.add_shape(type="line", x0=-2.5, y0=-2.5, x1=2.5, y1=2.5, line=dict(dash="dot", color="grey"),
                      row="all", col="all")
    return fig


def residual_pcoa_figure(coords, var, res, rows, lab, arr, first, second) -> go.Figure:
    df = coords.assign(residual=res, label=rows[lab].astype(str).values,
                       info=rows["patient"].astype(str) + " · " + rows["timepoint"].astype(str) + " · "
                       + rows["site"].astype(str))
    lim = float(np.nanmax(np.abs(res))) or 1.0
    fig = px.scatter(df, x="PC1", y="PC2", color="residual", symbol="label", hover_data=["info"],
                     color_continuous_scale="RdBu_r", range_color=[-lim, lim], template=P.TEMPLATE, height=520,
                     labels={"PC1": f"PCo1 ({var[0]:.0%})", "PC2": f"PCo2 ({var[1]:.0%})", "label": lab,
                             "residual": f"not explained by {first}"})
    fig.update_traces(marker=dict(size=9, line=dict(width=0.5, color="black")))
    scale = 0.8 * float(np.abs(coords.values).max())
    d = arr["direction"] * scale * max(np.sqrt(max(arr["R2"], 0.0)), 0.15)      # length: sqrt(R²), as envfit
    fig.add_annotation(x=d[0], y=d[1], ax=0, ay=0, xref="x", yref="y", axref="x", ayref="y", showarrow=True,
                       arrowhead=3, arrowwidth=2, arrowcolor="black", text=f"residual (R² {arr['R2']:.2f})")
    fig.update_layout(legend=dict(orientation="h", y=-0.15), title=f"{second} PCoA, coloured by what {first} leaves")
    return fig


def rda_figure(rda, res, rows, first, second) -> go.Figure:
    df = rda["coords"].assign(residual=res, study=rows["study"].astype(str).values,
                              site=rows["site"].astype(str).values)
    lim = float(np.nanmax(np.abs(res))) or 1.0
    fig = px.scatter(df, x="constrained", y="unconstrained 1", color="residual", symbol="study",
                     hover_data=["site"], color_continuous_scale="RdBu_r", range_color=[-lim, lim],
                     template=P.TEMPLATE, height=480,
                     labels={"constrained": "axis of the residual (constrained)",
                             "unconstrained 1": "largest remaining difference", "residual": f"not explained by {first}"})
    fig.update_traces(marker=dict(size=9, line=dict(width=0.5, color="black")))
    fig.update_layout(legend=dict(orientation="h", y=-0.15),
                      title=f"{second} along what {first} leaves unexplained (study, site, skin type partialled out)")
    return fig


def coef_figure(tab: pd.DataFrame, title: str) -> go.Figure:
    if tab.empty:
        return go.Figure()
    t = tab.iloc[::-1]
    fig = go.Figure(go.Bar(x=t["coefficient"], y=t["feature"].astype(str), orientation="h",
                           marker=dict(color=t["same sign"], colorscale="Greys", cmin=0.5, cmax=1,
                                       colorbar=dict(title="same sign")),
                           hovertemplate="%{y}: %{x:.3f}<extra></extra>"))
    fig.add_vline(x=0, line_color="black", line_width=1)
    fig.update_layout(template=P.TEMPLATE, height=180 + 22 * len(t), title=title,
                      xaxis_title="standardised coefficient")
    return fig
