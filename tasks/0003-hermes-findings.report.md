# Report 0003: What the real data showed (report 0002): second visits, Biotaviz proportions, stage labels

- **Date:** 2026-12-01
- **Ran by:** hermes (implementer)
- **Patch applied:** yes — the code of this task was already in the working tree when I ran it
  (the second-visit timepoints, the proportions-tree reader, the stage-label fix and the tests);
  nothing had to be applied or changed in this session.

## Tests

- Command: `hermes\python.cmd -m pytest tests` (the project's Python 3.12 environment)
- Result: 139 passed, 0 failed. The demo-drive test that failed in report 0002
  (`test_scores_are_matched_without_conflicts`) now passes.

## Real data

- What was loaded (drive mode, all studies, all recognised files, Load all): studies 1806, 1947,
  2230; skin microbiome in all three (each as the read-count and the proportions export), gut
  microbiome in 1806 and 1947 (both export variants), energy metabolism in 1806 (blister and
  plasma). Seven metadata files combined, one per data file. **No ceramide file is on the drive
  used for this run**, so the 1947 ceramide checks below could not be exercised on real data.
- Counts (samples / patients):
  - skin: 500 / 101 — 1806: 87 (baseline 63, follow-up 24); 1947: 160 (baseline 42, mid 39,
    mid2 39, follow-up 40); 2230: 253 (baseline 155, follow-up 98)
  - gut: 101 / 58 — 1806: 59 (baseline 35, follow-up 24); 1947: 42 (baseline 22, follow-up 20)
  - energy 1806: 232 / 36 — baseline 87 (77 + 10 single-visit healthy-control samples), mid 72,
    follow-up 48 (label `111`), follow-up2 25 (label `112`)
- The task's checks:
  - 1806 energy `111` / `112` are kept as two timepoints: `111` → follow-up (48 samples),
    `112` → follow-up2 (25). No "averaged" note for energy. **Pass.**
  - 1947 `61` / `62`: the mapping is in place (`61` → mid, `62` → mid2), but with no ceramide
    file on this drive it is only exercised by the tests here. (The skin file's labels on this
    drive are `visit1` / `visit2` / `visit2.1` / `visit99` → baseline / mid / mid2 / follow-up,
    and `timepoint_map.csv` shows `visit2.1` as mid2 and the energy `112` as follow-up2.)
  - Both export variants of one sample set are recognised as such and load to the same data:
    with all files loaded, 618 samples are in two files with the same profile (one sample, the
    first file used); loading both variants, only the read-count files, or only the proportions
    files gives **identical skin and gut sample and patient counts** (skin 500 / 101, gut
    101 / 58 in all three loads), and there is no "in two files" discrepancy (0 flags). **Pass.**
  - Share of "Unclassified" at genus level, median per sample, rounded to 0.01: skin
    read-counts 0.00 vs proportions 0.00; gut 0.00 vs 0.00 (both below 0.001). About the
    same. **Pass.**
  - 1947 stage values (as labels): IA, IB, FMF — a group label (`MF`) is not among them.
    **Pass.** In this run the note "… hold a group label, not a stage" did not appear, because
    the loaded files all matched the newer 1947 metadata file; the older file that writes the
    group label into the stage column was not selected. That path is covered by the tests.
- Loading notes, in words (ids in the notes were summarised, not copied):
  - all five proportions files were read as proportions (a note per file);
  - 4 skin samples of 1947 and 17 of 2230 have no metadata row and were not used (reported,
    not filled in);
  - a number of metadata rows have no microbiome data in the loaded files (1947: 33, 1806: 1);
  - 17 skin metadata rows of 1947 have no lesion status and are not used;
  - energy: all 36 patients linked to the metadata on the number of the id; 10 blister samples
    kept as their own site (no site label); a small share of zero values left out;
  - a few skin patient/site/timepoint combinations have more than one sample and are averaged
    (the pre-existing duplicate-sample rule — not the two-visit averaging this task fixes);
  - 6 persons are in two studies and are linked; several patients have more than one lesion per
    visit, and the most severe one is used where one lesion is needed;
  - a number of visits have differing global-severity rows in the metadata; the rules applied
    (a matched sample keeps its own row's value; nothing is averaged or maximised).
- Compared with before: the two energy visits that used to collapse to one timepoint (and
  produce an "averaged" note in report 0002) are now two timepoints with all 232 samples kept;
  the proportions export no longer comes out almost all "Unclassified"; the skin/gut sample
  counts are the same whether both, only one, or the other export is loaded.

## Problems

1. **The Data-setup list mislabels the proportions exports.** All ten microbiome files —
   including the five proportions (companion) exports — are listed as "Biotaviz tree
   (read counts)"; no file is listed as "(proportions)", so the list does not show one of
   each per sample set. Loading itself is unaffected: the full-file reader detects all five
   as proportions and the loaded data is identical across the three loads above. Cause, in
   words: the classifier reads only the first 40 rows of the file to classify it; in these
   files the first-level (phylum) rows inside that window sum to far less than 1, so the
   proportions test (first level sums to 1 or 100 while the root is far larger) cannot be
   met from the head and falls back to "read counts". Consequences that are visible but
   harmless here: the list wording, and the "read counts first" ordering, which in this
   file set happens to work out by file-name order. Whether the main data drive shows the
   same depends on the row order of its exports.

## Checker

- (for the checker) Compare with task 0003: tests pass; on the real data the two visits are
  kept apart (energy), the two export variants are one sample with identical counts and no
  discrepancy, the Uncl medians agree, and 1947 stages hold no group label — all verified
  above. The one item the real data does not show (1947 ceramide `61` / `62`) is absent from
  the drive used, and the proportions label is wrong on the drive list (Problem 1). Anything
  else to fix?
- Claude, 2026-12-02: the report matches the task; done. Problem 1 reproduced with a synthetic tree
  listed depth-first (the first 40 rows hold one or two phyla): the drive list now also recognises a
  proportions export by fractions in the taxon rows next to whole reads in the root (patch 0035, check
  in task 0005). The 1947 ceramide `61` / `62` stays covered by the tests until a ceramide file is on
  the drive.

## Safe to share (tick all before this report leaves myDRE)

- [x] No patient, subject or sample ids (also not in pasted notes or error messages)
- [x] No measured values, dates of visits or birth dates
- [x] Only counts per study / modality / timepoint / site, labels, column names and descriptions
