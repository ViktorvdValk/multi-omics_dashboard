# 0003: What the real data showed (report 0002): second visits, Biotaviz proportions, stage labels

- **Status:** done (checked by Claude 2026-12-02; the drive-list label of report Problem 1: patch 0035, task 0005)
- **Owner:** Claude (code, patch 0030), hermes (run on the real data, report)
- **Patch:** 0030 (after 0025–0029, rebased on `main`)

## Why

Report 0002 found four things in the real data that the code got wrong:

1. 1806 energy `111` and `112`, and 1947 ceramides `61` and `62`, are two visits each (patients have samples at
   both), but were mapped to one visit, so a patient's two samples were averaged.
2. The microbiome files exist as two exports of the same samples: read counts, and proportions (root still the
   reads). The proportions export was divided by the reads and came out almost all "Unclassified".
3. An older 1947 metadata file writes the group label in the stage column, so `MF` appeared as a stage.
4. (Repository) a stray copy of `literature/overview.md` at the root: removed.

## What Claude did (patch 0030)

- Timepoint `follow-up2` after `follow-up`; `studies.toml`: 1806 `112` -> follow-up2, 1947 `62` -> mid2.
- `load_studies.read_biotaviz` recognises a proportions tree and reads it as proportions; the drive list says
  "Biotaviz tree (read counts)" or "(proportions)"; a sample in both exports with the same profile is one sample,
  taken from the read-count file, without a discrepancy.
- `discovery.combine_metadata`: a group label in the stage column is left empty (note on Data setup); `mf` is no
  longer an MF stage.
- Tests: `tests/test_hermes_findings.py`; the demo-drive test that failed in report 0002 passes with the new spec.

## Done when

- [ ] All tests pass: `hermes\python.cmd -m pytest tests`.
- [ ] On the real data (drive mode, all studies, all recognised files, Load all):
  - no "averaged" note for energy or ceramides; `timepoint_map.csv` shows 1806 energy `112` as follow-up2 and 1947
    `62` as mid2;
  - every microbiome file is listed as "Biotaviz tree (read counts)" or "(proportions)", and the two exports of one
    sample set are recognised as such (one of each);
  - loading both exports gives the same skin and gut sample counts as loading only the read-count files, the note
    "... sample(s) are in two files with the same profile", and no discrepancy with the rule "in two files";
  - the share of "Unclassified" at genus level is about the same with only the proportions export as with only the
    read-count export (give both medians, rounded to 0.01);
  - the stage values of 1947 (as labels) no longer include a group label; the note "... hold a group label, not a
    stage" names the file's study folder only.

## Do not

- Change `demo_spec.toml` values or the decisions of this task; if the real data disagrees, report it.
- Copy loading notes with ids into the report: summarise them.

## Report back

Counts per study / modality / timepoint before and after (energy, ceramides), the microbiome checks above (counts,
medians), the stage labels of 1947 and the number of rows changed, and anything that still looks wrong.
