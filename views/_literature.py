"""The 'Literature' tab of the single-modality pages and the one-line summary on their Overview tab.

The findings come from literature/findings.csv (see literature.py and literature/README.md). The check against the
loaded data is descriptive: the direction of medians in the samples selected in the sidebar, not a test."""
from __future__ import annotations

import streamlit as st

import literature as LIT
from views import _common as C


@st.cache_data(show_spinner=False)
def _tables():
    return LIT.load_findings(), LIT.load_references()


def _page(ds, md):
    findings, refs = _tables()
    table, keys = LIT.page_table(ds, md, findings, refs)
    return table, keys, refs


def summary(ds, md):
    """One line for the Overview tab: how many findings, and how many the selected data agree with."""
    try:
        table, _, _ = _page(ds, md)
    except Exception:                    # the literature folder is missing or broken: the page works without it
        return
    if table.empty:
        return
    agree, disagree = int(table["Agree"].eq("✓").sum()), int(table["Agree"].eq("✗").sum())
    st.caption(f"Literature: {len(table)} published finding(s) for these diseases; the selected samples go the same "
               f"way for {agree} and the other way for {disagree}. See the Literature tab.")


def tab(ds, md):
    try:
        table, keys, refs = _page(ds, md)
    except Exception as exc:
        st.info(f"The literature tables could not be read ({exc}).")
        return
    diseases = LIT.loaded_diseases(md)
    if table.empty:
        st.info("No literature findings for the diseases of the selected samples (or no patients selected).")
        return
    st.caption(f"Published findings on {ds.label.lower()} in {', '.join(diseases)}, and what the samples selected in "
               "the sidebar show. 'This data' is descriptive: the direction of medians (per person), of paired "
               "lesional / non-lesional differences or of a rank correlation; ≈ when fewer than 60% of the pairs "
               "move the same way, medians differ by less than 10%, or the correlation is weaker than 0.1. It is not "
               "a test: use the Statistical analysis tab for that. ✓ same direction, ✗ the other way, – nothing to "
               "compare.")
    related = sorted({d for d in table["Disease"] if "(from " in d})
    if related:
        st.caption("No published findings for this modality in " + ", ".join(sorted({d.split(' (')[0] for d in related}))
                   + "; the findings of related diseases are shown instead (marked 'from ...').")
    C.table(table, column_config={"Note": st.column_config.TextColumn(width="large")})
    with st.expander(f"References on this page ({len(keys)})"):
        for k in keys:
            if k in refs.index:
                st.markdown("- " + LIT.citation(refs, k))
        st.caption("Full overview, ordered by modality and disease: literature/overview.md in the repository.")
