# 0010: Persistent analyses across pages and reusable patient subgroups

- **Status:** code done (Claude, 2026-12-14, on main); hermes: run the tests and the real data, report
- **Owner:** Claude (code, pushed to main), hermes (pull, run the tests and the real data, report)
- **Patch:** none: the change is on `main`

## Why

1. Switching pages in the dashboard resets sidebar controls because Streamlit drops unrendered widget keys;
   as a result, previously run statistical analyses no longer match the reset settings and have to be re-run.
2. Clusters found on the **Subtypes** tab (or visual subgroups spotted in scatter plots) cannot currently be
   saved, named, and reused as grouping variables in other analyses (e.g. comparing a ceramide-derived
   subgroup on skin microbiome or filtering by it in Subset explorer).

## What was done (Claude, 2026-12-14)

- **Widget & analysis persistence (`app.py`, `views/_common.py`)**:
  - `persist_widget_state()` preserves non-transient control widget keys across `st.navigation` page switches
    (excluding buttons, downloads, and chart selection keys), so sidebar filters, `Compare by` choices, and
    completed statistical analyses (`*_analysis`) persist when switching pages/tabs.
- **Reusable patient subgroups (`subgroups.py`, `views/_common.py`, `views/_cohort.py`, `explore.py`, `views/explore.py`)**:
  - `subgroups.py` holds the pure logic: `build_from_clusters`, `build_from_selection`, `negative_label`,
    `apply_to_metadata`, and `extract_selected_patients`.
  - **Subtypes tab (`views/_cohort.py`)**:
    - **Save all clusters** button saves all k clusters under a user-chosen variable name.
    - **Select cluster(s)** multiselect allows choosing one or multiple clusters, giving the subgroup a custom
      label, and optionally specifying the negative/other label (defaults to `not <label>` when left blank).
    - The Subtypes PCA scatter plot also supports box/lasso selection directly via `selectable_scatter`.
  - **Other scatter plots (`views/explore.py`)**:
    - Ordination and two-variable scatter plots support box/lasso selection with custom naming and automatic
      `not <label>` fallback for unselected patients.
  - **Reuse everywhere (`views/_common.py`, `explore.py`)**:
    - Saved subgroups are stored in `st.session_state["custom_groups"]` (memory only; no IDs written to disk)
      and attached as patient-level metadata columns.
    - They appear automatically in `Compare by` on every single-modality page (with an exploratory note when
      tested back on the same modality) and under `Metadata` in Subset explorer (Criteria and Colour by), with
      a sidebar **Saved subgroups** expander to inspect or remove them.
- **Synthetic tests**: `tests/test_subgroups.py`.

## Done when

- [ ] `hermes\python.cmd -m pytest tests` (or `.venv/bin/python -m pytest tests`) passes, including
      `tests/test_subgroups.py`.
- [ ] Run a statistical analysis on one single-modality page, switch to another page, and switch back:
      sidebar settings and the completed analysis table remain visible without re-running.
- [ ] On a single-modality **Subtypes** tab, save all clusters with a button, and also save a multi-cluster
      subgroup with a custom name (leaving the negative label blank -> becomes `not <name>`).
- [ ] In **Subset explorer**, lasso-select points on a scatter/ordination plot, name the subgroup, save it,
      and confirm it appears in `Compare by` on another modality page and in Subset explorer `Metadata`.
- [ ] AppTest / page smoke renders cleanly with no exceptions.

## Do not

- Put patient, subject, or sample ids or measured values in the report.
- Write patient-level subgroup mappings to disk automatically.

## Report back

- Test suite result (total passed / failed).
- Whether analyses and sidebar controls persist across page switches.
- Whether saving all clusters, multi-cluster subgroups (with default `not <name>`), and lasso-selected
  subgroups works and appears in `Compare by` and Subset explorer on another modality.
- Any UI or edge-case issues found on real data (counts / descriptions only, no ids).
