# SKINERGY: what the dashboard is prepared for

SKINERGY (NGID consortium; protocol: Koster et al., JEADV 2026, doi 10.1111/jdv.70311; NCT07021495) will deliver
multi-omics data on six skin diseases and healthy volunteers. Its data does not exist yet. This file says what the
dashboard expects, what it does with it, and what is still a guess. Literature: `literature/skinergy.md`.

## The study, as far as the dashboard needs it

| | |
|---|---|
| Diseases | atopic dermatitis (AD), plaque psoriasis, hidradenitis suppurativa (HS), chronic spontaneous urticaria (CSU), cutaneous lupus erythematosus (CLE), mycosis fungoides (MF); healthy volunteers (HV) |
| Visits | baseline, 3 and 6 months (12 months optional); HV baseline and 3 months. Map them on Data setup like other studies (e.g. M0 baseline, M3 mid, M6 follow-up) |
| Skin samples | biopsies (bulk RNA-seq, spatial transcriptomics, imaging mass cytometry, MALDI-MSI), tape strips (proteomics, lipidomics), swabs (microbiome); lesional and non-lesional |
| Blood | plasma (metabolomics, circulating proteins), blood transcriptome |
| Aims | treatment response over time; responders vs non-responders; signatures of variation in response; associations with severity; unrecognised subtypes |
| Integration | lesional site biology; systemic effects (lesion and plasma); cross-disease comparison |

## Diseases (studies.toml)

AD, HS, CSU and CLE are new `[diseases.*]` blocks (labels that recognise the group, stages, related diseases for the
Literature tab). SKINERGY gets its own `[studies.<number>]` block once its study number and files are known: `intake.py`
drafts it from the drive.

## Response (studies.toml `response`)

A patient's response is the change of the disease's score (the metadata's `global_severity`) from baseline to the
last visit with a score. Defaults from the literature, until SKINERGY's own definitions (protocol Appendix S1) are
known; change them in `studies.toml`:

| Disease | Score | Responder | Partial | Complete |
|---|---|---|---|---|
| AD | EASI | EASI-75 | EASI-50 | |
| Psoriasis | PASI | PASI-75 | PASI-50 | |
| HS | IHS4 | IHS4-55 | | |
| CSU | UAS7 | UAS7 at most 6 | | UAS7 0 |
| CLE | CLASI-A | CLASI-50 | CLASI-20 | |
| MF | mSWAT | mSWAT -50% | | mSWAT 0 |

The `global_severity` column must hold the disease's own score (EASI for AD, IHS4 for HS ...). HiSCR (HS) needs lesion
counts per type and is not computed.

The SKINERGY metadata will have a `treatment` column. It is a patient-level field (several values of one patient are
joined, e.g. after a switch); the Response tab counts responders per disease and treatment and can compare responders
and non-responders within one treatment, and the Subtypes tab tests clusters against treatment. A study without a
study treatment is marked `observational = true` in `studies.toml` (2230): its patients get no response.

## Modalities and their draft loaders

All in `omics_loaders.py` and `modalities/` (draft: a page appears only when the data is loaded). Formats assumed:

| Modality (page) | Assumed file | Feature | Analysis scale |
|---|---|---|---|
| Transcriptomics (skin biopsy, blood) | genes x samples counts (Ensembl id or symbol) | gene | ln of size-factor normalised counts per million (median-of-ratios); 2000 most variable genes plus the signature genes |
| Proteomics (tape strip, plasma) | Olink long (SampleID, Assay, NPX) or wide | protein | ln(2^NPX) |
| Metabolomics (plasma) | LC-MS wide or long (HMDB optional) | metabolite | ln concentration |
| Lipidomics (tape strip) | wide or long, species names like `PC 34:1`, `Cer 42:1;O2` | lipid species | ln concentration; class shares and ln(short / long ceramides) as indices |
| Spatial metabolomics (MALDI-MSI) | intensities per region of interest (sample, region, one column per m/z) | `m/z \| region` | ln intensity; the 2000 most variable |
| Spatial transcriptomics / proteomics (IMC) | one row per spot or cell, with a cell type (and region) | `cell type \| region` | shares of the sample's cells or spots |
| Skin microbiome (swab) | as now (Biotaviz) | taxon | as now |

The images themselves (MALDI-MSI, IMC, Visium) stay in the imaging software; the dashboard reads the tables
exported from it. Sites come from the metadata file: lesion status for skin, `plasma` or `blood` from the sample
source, `healthy` for healthy volunteers' skin.

**Signature scores** (`signatures.py`; transcriptomics and proteomics): type 2 (IL13, IL31, CCL17, CCL18, CCL26),
IL-17 (IL17A/F, IL23A, IL36G, DEFB4A), IL-22 / S100, type 1, type I interferon, B cell / plasma cell, barrier,
proliferation, mast cell: the mean z-score of the genes present (at least half of them).

## Analysis tabs (on every page where they apply)

| Tab | Question | Method |
|---|---|---|
| Response | Which features differ between responders and non-responders, before treatment and in their change? | response per patient (above), all treatments or one; Mann-Whitney U per feature, Benjamini-Hochberg q; partial responders left out of the comparison |
| Cross-disease | What is shared between diseases, what is specific? | each disease vs healthy volunteers (lesional or chosen site, baseline): median difference, Mann-Whitney U, q; per feature: specific (one disease), shared (several, same direction), opposite |
| Subtypes | Are there groups of patients with a similar profile? | k-means on principal components of the 25% most variable features; silhouette width; at least 3 patients per cluster; association with disease, severity, treatment and response |
| Literature | Do published findings show in these data? | as before, with SKINERGY findings and `responders_vs_nonresponders` |

All tabs use all samples of the dataset (not the sidebar selection) and are exploratory: many features, small groups,
no correction for centre or other covariates, and for treatment only by choosing one. Confirmation needs models with those covariates (mixed
models for repeated visits, as the protocol plans) and another cohort for subtypes.

**Integrated analysis**: the "Integration approach" presets select the views of the three approaches; the user can
change them. MOFA (the protocol's planned method) is not part of the dashboard (the package is not installed in
myDRE); the distance spaces of the Integrated analysis page cover the same question of what the modalities share.

## Demo

`python make_demo_skinergy.py <folder>` writes a synthetic SKINERGY-like drive (study 9001: 8 per group, invented
effects listed in its header); `tests/test_skinergy.py` checks that the drafts find them. Nothing in it is real.

## Open questions (for the maintainer or the consortium)

1. SKINERGY's response definitions (protocol Appendix S1) and which score is the primary one per disease.
2. The study number and how visits and sites are coded in the metadata.
3. The formats per platform: RNA-seq counts or normalised data, Olink panel and NPX version, the lipidomics and
   metabolomics export, how MALDI-MSI and IMC data are summarised per region, spatial transcriptomics deconvolution.
4. The name and values of the treatment column (now read as `treatment` and a few other spellings), and whether a
   treatment can change between visits.
