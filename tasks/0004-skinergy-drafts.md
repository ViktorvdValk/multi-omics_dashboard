# 0004: Prepare for SKINERGY: draft loaders, response, cross-disease and subtype tabs, literature

- **Status:** in progress (hermes report written 2026-12-01; awaiting checker)
- **Owner:** Claude (code, patches 0031–0032), hermes (apply, run the tests and the existing real data, report)
- **Patch:** 0031–0033 (after 0025–0030)

## Why

SKINERGY (NGID; AD, psoriasis, HS, CSU, CLE, MF, healthy volunteers) will deliver transcriptomics, proteomics,
lipidomics, plasma metabolomics, MALDI-MSI and spatial data. The maintainer asked to prepare the dashboard before the
data exists: draft loaders, analysis tabs for its aims (treatment response, cross-disease, subtypes) and the
literature. Plan and open questions: `docs/skinergy.md`. Also: 1806 `111` / `112` and 1947 `61` / `62` are confirmed
as two visits (`docs/study_design.md`).

## What Claude did

- `studies.toml`: diseases AD, HS, CSU, CLE; a `response` rule per disease (EASI-75, PASI-75, IHS4-55, UAS7 at most 6,
  CLASI-50, mSWAT -50%) and `related` diseases; `study_config.py` checks them.
- Draft modalities (pages only when their data is loaded): transcriptomics, proteomics, metabolomics, lipidomics,
  MALDI-MSI, spatial transcriptomics / proteomics (`omics_loaders.py`, `modalities/`); signature scores
  (`signatures.py`).
- Tabs Response, Cross-disease and Subtypes on every single-modality page where they apply (`views/_cohort.py`,
  `response.py`, `crossdisease.py`, `subtypes.py`). They also appear on the existing pages (psoriasis PASI, MF mSWAT).
- Integrated analysis: "Integration approach" presets (lesional site, systemic, cross-disease).
- Literature: `literature/skinergy.md`, 24 findings and 38 references; the Literature tab checks gene, protein, lipid
  and metabolite findings and responders vs non-responders.
- Synthetic SKINERGY-like drive `make_demo_skinergy.py` (study 9001) and `tests/test_skinergy.py`.
- (0033) Treatment: the metadata's `treatment` column is a patient field of every dataset; the Response tab works per
  treatment; 2230 is observational (`studies.toml`), so its patients get no response.

## Done when

- [ ] All tests pass: `hermes\python.cmd -m pytest tests`.
- [ ] On the real data (drive mode, all studies, all recognised files, Load all): the same files are recognised as
      before (no file of 2230, 1947 or 1806 is now taken as transcriptomics, proteomics, metabolomics, lipidomics,
      MALDI or spatial), the same datasets load with the same sample counts, and no new page appears.
- [ ] The Response tab on the skin microbiome, ceramides and energy pages: number of patients per study, disease and
      response level (complete / responder / partial / non-responder) and the number without a response (no score
      at baseline or later). Does the rule fit the score in the metadata (PASI for psoriasis, mSWAT for MF)? Study
      2230 must not appear (the tab says it is observational). Does any metadata file have a treatment column (name
      only, no values)?
- [ ] The Cross-disease and Subtypes tabs open without an error on every page (say which show "too few" messages).
- [ ] The Literature tab: no error; the number of findings shown per page.

## Do not

- Change the draft loaders, `make_demo_skinergy.py`, the response rules or the decisions of this task to make
  something fit; if the real data disagrees, report it.
- Put per-patient response, ids or values in the report: counts per study, disease and level only.

## Report back

The checks above (counts only), messages and errors in the new tabs, and anything that looks wrong.
