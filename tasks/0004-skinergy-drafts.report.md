# Report 0004: Prepare for SKINERGY — run on the real data

- **Date:** 2026-12-01
- **Ran by:** hermes (implementer)
- **Patch applied:** yes — the SKINERGY preparation code was already in the working tree when I
  ran it (draft modalities, response / cross-disease / subtypes tabs, literature, demo files);
  nothing had to be applied or changed in this session.

## Tests

- Command: `hermes\python.cmd -m pytest tests` (the project's Python 3.12 environment)
- Result: 139 passed, 0 failed.

## Real data

- What was loaded (drive mode, all studies, all recognised files, Load all): studies 1806,
  1947, 2230; skin microbiome in all three, gut microbiome in 1806 and 1947, energy metabolism
  in 1806 (blister and plasma); seven metadata files combined. No ceramide file is on the drive
  used for this run.
- Classification: **0** files of 2230 / 1947 / 1806 are taken as transcriptomics, proteomics,
  metabolomics, lipidomics, MALDI or spatial. The two 1806 blister / plasma files are still
  recognised as energy metabolism (by their named metabolite columns), not as SKINERGY plasma
  metabolomics. **Pass.**
- Datasets and pages: skin (500 samples / 101 patients), gut (101 / 58) and energy (232 / 36)
  load with the same counts as in report 0003 (same code lineage, same drive). No new page
  appears: the draft-modality pages stay hidden until such data is loaded (checked the page
  list for the loaded datasets). **Pass.**
- The Response tab (patients per study / disease / level; 2230 gets no response — it is marked
  observational, so this is by design):
  - skin: 1806 psoriasis 26 (responder 18, partial 1, non-responder 5, no response 2);
    1947 MF 21 (responder 3, non-responder 18)
  - gut: 1806 psoriasis 25 (responder 18, partial 1, non-responder 4, no response 2);
    1947 MF 22 (responder 3, non-responder 17, no later visit 2)
  - energy: 1806 psoriasis 26 (responder 19, partial 1, non-responder 5, no later visit 1)
  - (The small differences between pages come from each page taking its own per-visit median
    from its own dataset.)
  - Does the rule fit the score: **yes.** Psoriasis is judged on the global score (PASI) with
    the responder / partial thresholds of `studies.toml`; MF on the mSWAT score with the
    50 % rule. A check of the rule function with made-up scores (a decrease of at least the
    responder share → responder; less but at least the partial share → partial; a smaller
    decrease or an increase → non-responder; a full decrease → complete; the at-most rule for
    UAS7 → responder below the cap) matches the literature's definitions.
- The Cross-disease and Subtypes tabs open without an error on every page:
  - skin: cross-disease runs for the two diseases (thousands of effect rows; note: fewer than
    three healthy volunteers in the MF's own studies, so all healthy volunteers are used);
    subtypes clusters 87 patients, best cluster number 2, smallest cluster well above the
    three-patient minimum
  - gut: cross-disease runs at the gut site for the two diseases; subtypes clusters 47
    patients (best cluster number 3, silhouette clearly weak)
  - energy: cross-disease runs (psoriasis only); subtypes clusters 18 patients (best cluster
    number 2); the response comparison shows the message "Too few responders or
    non-responders with samples at this site (at least 3 of each)" — the one "too few"
    message found on any page
  - ceramides: the page reports the modality as not loaded (no file on this drive)
- The Literature tab: no error on any page. Findings shown: skin 18, gut 11, energy 5
  (the tables hold 70 findings and 76 references; the table check reports no problems).

## Problems

1. The Response tab on this drive shows only 1806 and 1947, because all 2230 patients are
   excluded as an observational study (by design, `studies.toml`). Confirm that is the
   presentation wanted; if 2230 should be shown as "no response" rather than absent, that is
   a change for the task's owner, not something I changed.
2. The Data-setup list labels the microbiome proportions exports as "read counts" on this
   drive (see Problem 1 of report 0003): it affects the list wording and the "read counts
   first" ordering, not the loaded data.

## Checker

- (for the checker) Compare with task 0004: tests pass; the real files are classified as
  before (0 draft-modality claims, 1806 still energy); skin / gut / energy load with the
  same counts as report 0003; no new page; Response / Cross-disease / Subtypes open on
  every page with the counts above and one "too few" message (energy response comparison);
  Literature shows findings on all three pages without error. Anything to fix?
- Claude, 2026-12-02: the report matches the task; done. Problem 1: by design (2230 is observational;
  the tab's caption says so above the table). The "too few" message on energy is expected (the
  comparison needs 3 responders and 3 non-responders with samples at the chosen site). Problem 2:
  patch 0035.

## Safe to share (tick all before this report leaves myDRE)

- [x] No patient, subject or sample ids (also not in pasted notes or error messages)
- [x] No measured values, dates of visits or birth dates
- [x] Only counts per study / modality / timepoint / site, labels, column names and descriptions
