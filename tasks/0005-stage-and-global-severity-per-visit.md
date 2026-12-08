# 0005: Stage per visit (never lower), a 0 global severity next to a lesional score; proportions on the drive list; fewer notes; metadata per study

- **Status:** open
- **Owner:** Claude (code, patches 0034–0039), hermes (apply, run the tests and the real data, report)
- **Patch:** 0034–0039 (in main since commit `FIX:Severity_issue`); run together with task 0006

## Why

The maintainer: a stage can change over the visits but never get lower (IA to IB is possible, IB to IA never); and
whenever a non-lesional sample has global severity 0 while the lesional samples of that visit have a non-zero
value, the 0 is wrong and must be ignored. Until now the stage was one per patient (the first in the file), and the
0 made the rows of a visit disagree, so samples matched only to the visit got no global severity.

## What Claude did (patch 0034)

- `studies.toml`: `stage_order` for MF (IA < IB < IIA < IIB < III(A/B) < IVA(1/2) < IVB); `study_config.stage_rank`.
- `datasets.apply_sample_metadata`: the stage of every sample is the stage of its visit (else of the last earlier
  visit with one); a lower stage after a higher one keeps the higher one, with a note; several stages at one visit:
  the highest. A 0 global severity on a non-lesional row (skin, nostril, blister, plasma, gut) next to a lesional
  score of the same visit is ignored, with a note. Data setup's sample check counts it as expected.
- Tests: `tests/test_visit_rules.py` (synthetic SKINERGY drive with edited stages and scores).
- (0035, report 0003 Problem 1) The drive list read a proportions export as "read counts" from its first 40
  rows (a tree listed depth-first shows only one or two phyla there). `load_studies.biotaviz_values` now also
  recognises fractions in the taxon rows next to whole reads in the root.
- (0036, maintainer: fewer notes) Data setup shows only the loading notes worth a look ("To check after loading");
  routine notes are under "All loading notes" (closed). `loading_notes.py` lists the routine ones.
- (0037, maintainer) One metadata file per data file (newest version) for every data file of the loaded studies,
  combined per study; only what cannot be matched is shown; visit codes of the metadata of modalities that are not
  loaded are proposed per file; a stage change between visits and a linked patient id are no discrepancies.

## Done when

- [ ] All tests pass: `hermes\python.cmd -m pytest tests`.
- [ ] (0039) The 1947 gut samples are at `mid` and `follow-up` (no baseline), and at mid their global severity agrees
      with the skin samples of `visit2` (counts of gut samples with and without a global severity).
- [ ] On the real data (drive mode, all studies, all recognised files, Load all), from the loading notes (counts
      only): patients reaching a higher stage; visits with a LOWER stage than an earlier visit (per study), and
      whether those are errors in the metadata; non-lesional rows with an ignored 0 (per study); the number of
      visits with "different global severity values" before and after this patch. The maintainer is correcting
      the 2230 / 1947 metadata files (rows of one study's occasions in the other study's file, see
      `docs/study_design.md`): say which version of those files was on the drive, and the count per study after
      the correction.
- [ ] Data setup > "Check every sample against the metadata file": the number of differences before and after.
- [ ] The Data setup list: how many microbiome files are "Biotaviz tree (read counts)" and how many
      "(proportions)" (expected: one of each per sample set, five and five on the drive of report 0003), and the
      skin / gut sample and patient counts after Load all (expected: as in report 0003).
- [ ] Load all: Data setup > "Metadata files": how many files are used (before: 7) and which kinds (names in words,
      e.g. "the 1947 skin metadata, newest version"); is an older version used anywhere? The sample and patient
      counts per dataset (expected: as in report 0003).
- [ ] Load only the 1806 energy files: are group, stage / severity and global severity there for the same share of
      samples as with Load all (counts)? The same for only the 1947 skin microbiome. Any "To check" note that
      appears only in these partial loads?
- [ ] "To check after loading": how many notes, by kind in words. Is any of them routine (then name its kind), and
      is any note under "All loading notes" a problem that should have been shown (e.g. samples without a metadata
      row, patients not linked)?

## Do not

- Change the metadata files, the stage order or this rule to make something fit; report it.
- Put patient ids, stages per patient or values in the report: counts per study only.

## Report back

The counts above, and anything that looks wrong.
