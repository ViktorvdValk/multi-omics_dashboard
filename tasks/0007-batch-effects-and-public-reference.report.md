# Report 0007: Batch effects between studies, and the project in open research data

- **Date:** 2026-12-10
- **Ran by:** hermes (checker) on the real data drive
- **Patch applied:** yes (patches 0041–0043 already in the working tree; this run exercises them)

## Tests

- Command: `.venv/bin/python -m pytest tests`
- Result: **215 passed** in 186 s, 0 failed, 0 skipped.

## What rendered (real data, Load all)

- **Page "Batch & public data":** renders, with two tabs — **"Batch effects in the project"** (with a "Measure the study effect in every dataset" button) and **"Public reference"**. Both present, no render error on page load.
- **Skin microbiome page:** all tabs present and render without error, including **"Batch"** (with "Measure the study effect") and **"Public data"** (with a Methods expander, Contrast and Conditions controls). Also present: Overview, Composition, Diversity, Taxa, Statistical analysis, Literature, Response, Cross-disease, Subtypes (with a "Centre within study" option).
- **Public reference data is present** on the drive (`PUBLIC_REFERENCE/`: skin_microbiome, gut_microbiome, metabolites, ceramides), so the Public data / Public reference views have their reference to read from.

## Problems (the ones that matter)

- **Ceramides did not load** ("no subject column found", see report 0005). Consequence: the **Batch** and **Public data** tabs **for the ceramides modality** cannot show data — the ceramide table never makes it into the bundle. This is the single blocking item for the ceramide side of this task. The skin / gut / energy Batch + Public data views are unaffected.
- The Subtypes "The clusters follow the study" warning and the Cross-disease / Literature "study left out" notes are **data-dependent**: they only appear once a study is excluded or clusters track study. On this load they were not triggered for the views checked; they will surface when the relevant condition holds. (Not a defect — conditional by design.)

## Not verified (needs the maintainer / a full run)

- Pressing "Measure the study effect in every dataset" and reading the batch table end-to-end (heavy compute; not triggered in this smoke pass).
- The per-contrast cohort effect lists on Public data (needs a real Run).

## Checker

The page structure the task asks for is all present and renders cleanly on real data for skin/gut/energy: Batch + Public data tabs on the single-modality pages, the Batch & public data page, and the Public reference data is on the drive. The one real gap is ceramides not loading (no subject column), which leaves the ceramide Batch/Public-data views empty. Recommend fixing the ceramide subject column (0005) before signing off the ceramide portion of this task.

## Safe to share (tick all before this report leaves myDRE)

- [x] No patient, subject or sample ids (also not in pasted notes or error messages)
- [x] No measured values, dates of visits or birth dates
- [x] Only counts per study / modality / timepoint / site, labels, column names and descriptions
