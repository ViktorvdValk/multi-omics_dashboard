# 0009: Ceramide subject from the metadata file (matched by sample id)

- **Status:** open
- **Owner:** Claude (code, patch 0045), hermes (apply, run the tests and the real data, report)
- **Patch:** 0045 (after 0044)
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
  (e.g. col 0 `ceramide`, then `S01d-14TL`, `S01d-14NL`, …; a `subject` row of short numbers was added
  as a convenience). This is the transpose of the microbiome matrix (samples as rows).
- **The subject row in the data file does not match the metadata subject ids.** In 1806 the data file's
  `subject` row has `1, 2, 3, …` but the metadata subjects are `CMD00304_1`, `CMD00304_2`, … . So the
  data-file subject row cannot be used as the subject as written.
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
`1` vs `CMD00304_1`). Match by sample id. If a sample id in the matrix is absent from the metadata,
report it as a note (count + a couple of example ids), do not invent a subject.

## Done when

- [ ] `hermes\python.cmd -m pytest tests` passes. Add a synthetic test: a wide ceramide matrix whose
      subject exists only in the metadata file, matched by sample id -> loads with the correct subject;
      and a 1806-style case where the data-file subject row is the short form but the metadata subject is
      the long form (`CMD00304_1`) -> the long (metadata) id wins, via the sample id.
- [ ] Load all (drive mode, real data): ceramides loads for 1806, 1947 and 2230; the ceramides page
      shows sample and patient counts; no "no subject column found".
- [ ] Spot-check: for a few sample ids, the loaded ceramide subject equals the metadata
      `observation unit identifier` (1806: `CMD00304_1/_2/_3`, not `1/2/3`).
- [ ] Overlap & added value (0008) now offers ceramides as a block (ceramides first, skin microbiome
      second) and runs; the ceramide Batch / Public-data tabs (0007) have data.
- [ ] Notes as written (counts, study names, no ids in the report).

## Do not

- Put patient / subject / sample ids, values, R², AUC or p values in the report or in code comments.
- "Fix" the 1806 short ids by guessing or string-padding; the correct subject is the metadata one,
  reached through the sample id.
- Change the documented ceramide table format for skin/gut; this change is ceramide-loader only.

## Report back

Per study: did ceramides load, and how many samples / patients; a few sample-id -> subject spot-checks
(long form for 1806); whether Overlap & added value and the ceramide Batch / Public-data views now run;
any sample ids present in the matrix but missing from the metadata (count).
