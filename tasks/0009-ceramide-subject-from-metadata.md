# 0009: Ceramide subject from the metadata file (matched by sample id)

- **Status:** code done (Claude, 2026-12-10, on main); hermes: run the tests and the real data, report
- **Owner:** Claude (code, pushed to main), hermes (pull, run the tests and the real data, report)
- **Patch:** none: the change is on `main` (no patch file to apply)
- **Related:** 0007 (batch + public data, ceramides side), 0008 (Overlap & added value) — both are
      blocked until ceramides loads.

## Why

Ceramides do not load on the real data: the loader stops with "no subject column found", so the
ceramides page, the ceramide Batch / Public-data tabs (0007) and Overlap & added value (0008) are all
empty. The subject of every sample is actually present — in the metadata file — the same as for skin
and gut. The ceramide loader just does not use it.

## Observation (hermes, real data `metadata_dre`, 2026-12-10)

- All three studies (1806, 1947, 2230) carry the subject in the metadata file: the "Sample - NGID"
  sheet maps `sample identifier` -> `observation unit identifier` (the subject), with `visit`,
  `lesion site`, `global severity`, `local severity`, etc. in the same sheet. The "ObservationUnit"
  sheet is the subject roster.
- The ceramide concentration files are a wide matrix: **one row per ceramide, one column per sample**
  (col 0 `ceramide`, then one column per sample id; a `subject` row of short numbers was added as a
  convenience). This is the transpose of the microbiome matrix (samples as rows).
- **The subject row in the data file does not match the metadata subject ids.** In 1806 the data file's
  `subject` row has short numbers, but the metadata subjects are the long observation-unit ids (study
  prefix + number). So the data-file subject row cannot be used as the subject as written.
- **The sample id does match** between the data file (its sample column names) and the metadata
  (`Sample - NGID` `sample identifier`), for all three studies. Sample id is the reliable link.
- The microbiome loader (skin/gut) already works this way: it reads the abundance matrix and takes
  subject / site / timepoint from `ctx.meta_df`, matched by sample id. The ceramide loader
  (`ceramide_loader.ceramide_dataset` -> `datasets.tidy_table`) instead requires a `subject` column
  inside the concentration table, which the wide matrix cannot have.

## Fix (proposed)

Make the ceramide loader build the tidy table the way the microbiome loader does, so the subject comes
from the metadata file and the link is the sample id:

- Treat the wide table as a ceramide x sample matrix (ceramides as rows, samples as columns); drop the
  `subject` row (and any other non-ceramide label row).
- For each sample column, look up subject / site / timepoint / study from `ctx.meta_df` (the metadata),
  matched by sample id (Sample - NGID: `sample identifier` -> `observation unit identifier` = subject).
- Melt to long: `ceramide, sample, subject, study, site, timepoint, value`.
- Keep the existing ceramide name parsing and the class / carbon-number summary indices unchanged.
- Reuse the existing subject-matching helpers where they fit (`ID_LINK_COLUMNS` already includes
  `observation_unit`; `own_subject` / `match_subjects` handle the study-scoped id forms).

Do **not** use the data-file `subject` row as the subject: it does not match the metadata ids (1806:
short number vs observation-unit id). Match by sample id. If a sample id in the matrix is absent from the metadata,
report it as a note (count + a couple of example ids), do not invent a subject.

## Done when

- [ ] `hermes\python.cmd -m pytest tests` passes. Add a synthetic test: a wide ceramide matrix whose
      subject exists only in the metadata file, matched by sample id -> loads with the correct subject;
      and a 1806-style case where the data-file subject row is the short form but the metadata subject is
      the long form (study prefix + number) -> the metadata patient wins, via the sample id.
- [ ] Load all (drive mode, real data): ceramides loads for 1806, 1947 and 2230; the ceramides page
      shows sample and patient counts; no "no subject column found".
- [ ] Spot-check (in myDRE, not in the report): for a few sample ids, the loaded ceramide patient is the
      same patient that the skin / gut samples of that observation unit get (the dashboard reads the patient
      number from the observation-unit id, as for skin and gut), not the data file's own `subject` row.
- [ ] Overlap & added value (0008) now offers ceramides as a block (ceramides first, skin microbiome
      second) and runs; the ceramide Batch / Public-data tabs (0007) have data.
- [ ] Notes as written (counts, study names, no ids in the report).

## Do not

- Put patient / subject / sample ids, values, R², AUC or p values in the report or in code comments.
- "Fix" the 1806 short ids by guessing or string-padding; the correct subject is the metadata one,
  reached through the sample id.
- Change the documented ceramide table format for skin/gut; this change is ceramide-loader only.

## What was done (Claude, 2026-12-10)

- `ceramide_loader.py`: a table whose first column holds ceramide names and whose other columns are samples (no
  subject or value column) is read as a ceramide x sample table. Label rows (`subject`, `visit`, ...) are dropped
  with a routine note. Each sample column is looked up in the combined metadata of its study by sample id (exact,
  else ignoring case and separators when that gives one row); subject, visit and lesion status come from that
  row. Samples not in the metadata, or without a subject or lesion status there, are left out with a note
  (count + examples, shown in the dashboard only).
- The sample columns are matched to the metadata's `sample identifier`, else its `sample name` (maintainer: the
  ceramide metadata has both; which one the data files use is to be confirmed on the real data).
- 1806's observation unit identifier starts with the CMD number, not the study number (maintainer); `studies.toml`
  already lists it as a 1806 prefix, so the patient number is read after it, as for skin and gut. The data file's
  own `subject` row is not needed.
- Metadata files with `backup` in the name are no longer used (0006 report: a backup copy was picked for 1806).
- `modalities/ceramides.py` passes the combined metadata to the loader.
- `discovery.py`: a `tape strip` sample source counts as skin, so its local severity is kept and a healthy
  volunteer's tape strip coded `HS` is healthy skin.
- Test: `tests/test_ceramide_by_sample.py` (synthetic 1806-style workbook and matrix).
- If a study's ceramide columns are not the metadata's sample identifiers (none match), the loader stops with
  "none of the N sample columns was found in the metadata file": report that, with how the two id forms differ
  in words (no ids).

## Report back

Per study: did ceramides load, and how many samples / patients; whether the spot-checks agreed (yes/no and how
many checked, no ids); whether Overlap & added value and the ceramide Batch / Public-data views now run;
any sample ids present in the matrix but missing from the metadata (count); whether the columns matched on the
sample identifier or the sample name (in words); which metadata file each ceramide data file uses now (file names;
no `backup` file).
