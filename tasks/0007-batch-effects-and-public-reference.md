# 0007: Batch effects between studies, and the project in open research data

- **Status:** open
- **Owner:** Claude (code, patches 0041-0043), hermes (apply, run the tests and the real data, report), maintainer
  (puts `PUBLIC_REFERENCE` on the Z: drive)
- **Patches:** 0041-0043 (after 0040)

## Why

The maintainer: a data tab that positions the project's data in open research data, with batch effects taken into
account, and a check that batch is handled properly when the project's studies are compared.

## What Claude found (check of the existing code)

- Fine: the single-modality statistics compare within a study by default; the Integrated page permutes within
  study when 'Adjust for study' is on (the default with more than one study).
- Not fine, fixed in 0041:
  - Literature check and Cross-disease tab: patients were compared with the healthy volunteers of all their
    diseases' studies, and with every study's volunteers when a study had none. 2230 has no volunteers, so 2230's
    MF patients were compared with 1947's volunteers: that is batch. Now: each study against its own volunteers
    only, studies without them left out (with a note), per-study results combined.
  - Responders against non-responders, and the correlation with global severity, pooled the studies. Now per
    study, combined (Stouffer, weighted by size).
  - Subtypes: nothing said whether clusters follow the study. Now the association with study is shown (with a
    warning when p < 0.05), and 'Centre within study' clusters without it.
  - The sequencing run (`sequencing_batch` / `batch` / `plate` column) was read but not used. Now it is kept per
    sample (matched by sample id) and checked for confounding.

## What Claude did

- **0041** `batch.py`: confounding (Cramér's V), study effect (PERMANOVA R² among healthy volunteers, all samples,
  disease group within study), persons in two studies as a bridge, the features that differ most between the
  studies' volunteers, the stratified test, centring within study, ComBat (pictures only, refused where a group is
  in one batch only). The fixes above. Tab **Batch** on every single-modality page with more than one study.
- **0042** `reference.py`, `views/_reference.py`, page **Batch & public data**, tab **Public data** (skin and gut
  microbiome, ceramides, metabolites). Reads `Z:\PUBLIC_REFERENCE\` (format: `reference/README.md`). Only
  differences within a cohort are compared: forest plot of effects per cohort with the public pool, verdict per
  feature (as in public data / stronger / weaker / opposite), percentiles of each cohort's own controls, similarity
  of effect profiles, ordination as measured / centred on own controls / ComBat. The demo data has a synthetic
  reference (`make_demo_reference.py`).
- **0043** `reference/build_reference.py` and `reference/sources.toml`: builds the reference outside myDRE from
  GEO, MGnify, Metabolomics Workbench and downloaded tables. Claude built it from three GEO series (MF skin x2,
  psoriasis gut); the maintainer puts that folder on Z:.
- Tests: `tests/test_batch_reference.py` (synthetic only).

## Done when

- [ ] All tests pass: `hermes\python.cmd -m pytest tests`.
- [ ] The maintainer has put `PUBLIC_REFERENCE` on Z:. Page **Batch & public data** > Public reference: per modality,
      the cohorts listed and the number of persons and samples per cohort; any ⚠ note as written (they hold file
      and cohort names only).
- [ ] Load all (drive mode). Page **Batch & public data** > Batch effects in the project: the table as shown
      (dataset, studies, studies with own healthy volunteers, the sequencing run / plate column). Press 'Measure the
      study effect in every dataset': did it run without an error? (Do not report the R² or p values.)
- [ ] Skin microbiome, gut microbiome, ceramides, energy metabolism: does a tab **Batch** and a tab **Public data**
      appear, and do they render without an error? On **Public data**: the number of features measured in both,
      the contrasts offered, and per contrast the cohorts that get an effect (cohort names). On **Where the project
      stands**: per project study and contrast, the number of features per verdict (counts only).
- [ ] Cross-disease tab and Literature tab: the notes that say a study was left out (as written: they name the
      study and the disease, no ids).
- [ ] Subtypes tab: does the warning 'The clusters follow the study' appear (yes / no, per dataset)?
- [ ] Anything that looks wrong, in words.

## Do not

- Run `reference/build_reference.py` inside myDRE, or put anything of the project in `PUBLIC_REFERENCE`.
- Put ids, values, effect sizes, R², p values or per-patient lines in the report: counts, names of datasets,
  studies, cohorts and files, and yes / no only.

## Report back

The lists and counts above, and anything that looks wrong.
