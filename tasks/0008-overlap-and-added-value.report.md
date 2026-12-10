# Report 0008: Overlap and added value of ceramides and the skin microbiome

- **Date:** 2026-12-10
- **Ran by:** hermes (checker) on the real data drive
- **Patch applied:** yes (patch 0044 already in the working tree; this run exercises it)

## Tests

- Command: `.venv/bin/python -m pytest tests`
- Result: **215 passed** in 186 s, 0 failed, 0 skipped (includes `tests/test_added_value.py`, synthetic blocks with and without added value).

## Real data (drive: `metadata_dre`, Load all)

- **Page "Overlap & added value" renders** with the full form: First block (A), Second block (B), Outcomes, Settings (Folds, Repeats of the cross-validation, Permutations), and a Run button. No render error on page load.
- **Outcomes available (all four, as written on the page):**
  - local severity (local severity of the lesion)
  - global severity (global severity of the visit)
  - lesional vs non-lesional (lesional against no lesion)
  - response (baseline lesion of responders against follow-up)

## Problems (the blocking one)

- **Ceramides cannot be used as a block, so the task's core run ("ceramides first, skin microbiome second") cannot be performed.** The First block (A) selectbox offers only **Skin microbiome** and **Energy metabolism**; the Second block (B) offers **Energy metabolism**. Ceramides is absent from both, because the ceramide tables failed to load — "no subject column found" (see report 0005). The subject is only implicit in the ceramide sample-ID column names (e.g. a tape-strip code), and `tidy_table` (datasets.py) requires an explicit `subject` column.
- Because no ceramides block exists, **per-outcome counts (patients, samples, studies, features), the "ceramides as classes" run, the ⚠ notes, and the two-order / every-tab render checks all could not be exercised.** They are not failures of the page — they are blocked upstream by the ceramides load.

## Not verified (needs ceramides loading first)

- Did the Run complete without error and how long it took (minutes) — could not run with ceramides.
- Per-outcome patient/sample/study/feature counts and the shared/unique parts.
- Each outcome in detail, both orders, every tab rendering.

## Checker

The page and its full control set render cleanly, and all four outcomes are present and correctly worded. But this task is **blocked at the data level**: ceramides has no `subject` column, so it never loads and cannot be the first block. No overlap/added-value result can be produced on this data until the ceramide tables carry an explicit `subject` column (or a subject↔sample map). Recommend fixing the ceramide subject column first (report 0005), then re-running this task — the code itself (patch 0044) and its tests are in place and passing.

## Safe to share (tick all before this report leaves myDRE)

- [x] No patient, subject or sample ids (also not in pasted notes or error messages)
- [x] No measured values, dates of visits or birth dates
- [x] Only counts per study / modality / timepoint / site, labels, column names and descriptions
