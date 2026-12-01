# Literature overview for SKINERGY: diseases, modalities, response and integration

Search: December 2026, by Claude (web search; PubMed, PMC, publisher and repository pages), to prepare the dashboard
for SKINERGY before its data exists. Ordered by topic, then modality, then disease. Every claim is paraphrased from the
paper's abstract or results; directions are those the authors report. The direction-coded findings are in
`findings.csv` (shown on every modality page, checked against the loaded data); references in `references.csv`
(`checked = partly`: authors, volume or DOI still to be checked). The evidence labels are those of `overview.md`.

The findings for the current studies (skin and gut microbiome, ceramides, energy metabolism in MF and psoriasis) are in
`overview.md`; this file adds atopic dermatitis (AD), hidradenitis suppurativa (HS), chronic spontaneous urticaria
(CSU) and cutaneous lupus erythematosus (CLE), and the modalities SKINERGY adds.

---

## 0. The study

- **koster2026** – the SKINERGY protocol (NGID consortium): a Dutch multicentre, observational, longitudinal basket study
  of AD, psoriasis, HS, CSU, CLE and MF with matched healthy volunteers, in daily practice; patients start or restart
  a standard-care treatment and are followed for a year (visits at baseline, 3 and 6 months; 12 months optional;
  healthy volunteers at baseline and 3 months). Samples: skin biopsies (histology, transcriptomics, spatial analyses),
  tape strips (skin-surface proteomics and lipidomics), swabs (microbiome) and blood (circulating biomarkers,
  transcriptomics); spatial metabolomics by MALDI-MSI and imaging mass cytometry in sub-studies. Planned analyses:
  responders against partial and non-responders, lesional against non-lesional skin, patients against healthy
  volunteers, mixed models for repeated measures, multi-omics factor analysis. Response per disease follows established
  thresholds (its Appendix S1; not yet seen here: the defaults below are the literature's).

## 1. Response definitions (studies.toml `response`)

| Disease | Score | Responder | Partial | Source |
|---|---|---|---|---|
| AD | EASI | at least 75% lower (EASI-75) | at least 50% lower (EASI-50) | the usual endpoints of phase 3 trials |
| Psoriasis | PASI | PASI-75 | PASI-50 | as for AD |
| HS | IHS4 | at least 55% lower (IHS4-55) | – | **tzellos2023**; HiSCR (at least 50% fewer abscesses and nodules, no new abscesses or draining tunnels) needs lesion counts: **kimball2016** |
| CSU | UAS7 | at most 6 (well controlled); 0 = complete | – | **armstrong2023** |
| CLE | CLASI-A | at least 50% lower (CLASI-50) | at least 20% lower (smallest meaningful change: 4 points or 20%) | **klein2011** |
| MF | mSWAT | at least 50% lower (partial response or better); 100% = complete | – | **olsen2011** |

- IHS4-55 was chosen as the cut-off that best separated adalimumab from placebo in the PIONEER trials and goes with
  fewer nodules, abscesses and draining tunnels (**tzellos2023**). Unlike the HiSCR it includes draining tunnels.

## 2. Skin transcriptomics

### 2.1 Atopic dermatitis
- A meta-analysis of four lesional / non-lesional cohorts (MADAD, 595 genes) shows type 2 (and Th22) activation with
  lower differentiation and epidermal lipid genes; Th2 activation went with lower FA2H, FAR2 and ELOVL3 (**ewald2015**).
- RNA-seq: AD and psoriasis lesions share most dysregulated genes (about four in five AD genes), but AD is dominated by
  IL-13 (IL-4 nearly undetectable) and is more heterogeneous between patients (**tsoi2019**).
- Under dupilumab the lesional transcriptome moved progressively toward non-lesional skin: type 2 genes (IL13, IL31,
  CCL17, CCL18, CCL26), hyperplasia (KRT16, MKI67) and Th17 / Th22 genes fell, barrier and lipid genes (FLG, LOR,
  claudins, ELOVL3) rose (**guttmanyassky2019**).
- Tape-strip RNA-seq separates AD (Th2: IL-13, CCL17, CCL18) from psoriasis (Th17: IL-17A/F, IL-36A/G; Th1) and finds
  non-lesional AD closer to its lesions than non-lesional psoriasis is (**he2021**).

### 2.2 Psoriasis
- MAD-5 reference transcriptome of lesional versus non-lesional skin: 677 genes up, 443 down, across five cohorts
  (**tian2012**).
- IL-17A blockade (secukinumab) suppressed IL-23, IL-17A and beta-defensin 2 from week 1, with molecular resolution of
  most plaques by week 12 (**krueger2019**).

### 2.3 Hidradenitis suppurativa
- Lesions show strong B-cell and plasma-cell signatures, immunoglobulins and complement, with BTK and SYK signalling at
  the centre; HS skin differed from psoriasis and AD (**gudjonsson2020**).
- Non-lesional HS skin already lacks immune-regulatory pathways; disease progresses from memory B cells to plasma cells;
  an immune-activation (B-cell, leukocyte chemotaxis) signature BEFORE adalimumab went with non-response
  (**lowe2020**). A candidate baseline predictor for SKINERGY's HS cohort.
- Tertiary lymphoid structures sustain B-cell activity in lesions (single-cell and spatial sequencing; **hstls2024**).

### 2.4 Cutaneous lupus erythematosus
- Lesional and also normal-appearing lupus skin are type I interferon-rich; non-lesional skin primes for inflammation
  (single-cell and spatial RNA-seq; **billi2022**).
- Across CLE, psoriasis, AD and systemic sclerosis, lesional skin shares inflammatory signatures but each disease has
  unique features, more so in non-lesional skin (**martinez2022**).
- Blood: response of CLE to anifrolumab (type I IFN receptor blockade) paralleled suppression of interferon-stimulated
  genes in blood (**carter2023**).

### 2.5 Chronic spontaneous urticaria
- Small biopsy studies: lesions show adhesion (SELE), activation (CD69) and chemotaxis genes up, with IFN / JAK
  pathways (**patel2015**); severe antihistamine-refractory CSU shows immunological involvement of lesional and
  non-lesional skin (**gimenezarnau2017**); re-analysis of public data finds IL-4/13 and IL-17/23 signalling up in
  lesions (**prosty2022**). No RNA-seq cohort of CSU skin with treatment response was found.

## 3. Skin-surface proteomics and lipidomics (tape strips)

- AD on dupilumab: tape-strip proteomics (Olink) showed falls in MMP12, CCL13 / CCL17, IL-12B, CXCL1, S100A12, IL-6, IL-8
  and IL-17C, while CXCL9 / CXCL10 stayed high (**he2020**).
- AD stratum corneum: more short-chain NS ceramides, sphingomyelins and lysophosphatidylcholines and fewer long-chain
  species than healthy skin; IL-4 / IL-13 reduce ELOVL3 / ELOVL6 (**berdyshev2018**). The dashboard computes
  ln(short / long chain ceramides) from the lipid names (cer_short_long). For psoriasis and MF ceramides see
  `overview.md`, section 3.

## 4. Blood: circulating proteins and metabolites

- AD: serum CCL17 (TARC) is the most reliable severity marker (meta-analysis, pooled correlation about 0.6;
  **thijs2015**); serum TNC and CCL18 are higher in AD, as in the fibroblast-rich areas of lesions (**mitamura2023**).
- AD endotypes: unsupervised clustering of 147 serum mediators in 193 patients gave four clusters with different
  inflammatory profiles (**thijs2017**) – the template for the Subtypes tab.
- CSU: low total IgE before omalizumab predicts non-response (**ertas2018**); total IgE is a clinical variable, to be
  added to the metadata, not an omics feature.
- Psoriasis plasma: amino acids (essential and branched-chain) up, glutamine and cysteine down, carnitines changed
  (**chen2021**); reviews find mostly amino acid and lipid changes, still to be validated (**koussiouris2021**).
- AD plasma: oleamide and N-acetylaspartic acid more than 2-fold lower, branched-chain amino acid pathways changed
  (**ma2024**).

## 5. Skin microbiome (AD, HS)

- AD: Staphylococcus (S. aureus) rises in flares and lesions, with lower diversity (**kong2012**); dupilumab lowered
  S. aureus and raised diversity, in step with clinical improvement (**callewaert2020**).
- HS: the follicular microbiome of lesional and non-lesional skin differs from healthy controls; one microbiome type
  was found only in patients (**ring2017**).

## 6. Spatial methods

- Spatial transcriptomics, psoriasis: lesional and distant non-lesional skin are stratified by disease severity through
  macrophage-, fibroblast- and lymphatic-rich regions (**castillo2023**).
- Spatial transcriptomics, AD: COL18A1 fibroblasts with TNC and CCL19 and CCL13 / CCL18 macrophages in infiltrated areas
  (**mitamura2023**).
- Imaging mass cytometry, early MF (CHDR / LUMC): a 36-antibody panel on MF skin shows the spatial organisation of CD4 T
  cells and the myeloid compartment (**guo2022**).
- MALDI-MSI of skin: lipid classes localise by layer (ceramides, cholesterol and fatty acids in the stratum corneum,
  phospholipids in the viable epidermis; **tokoro2025**). No MALDI-MSI comparison of these diseases was found: a gap.

## 7. Integration

- Multi-omics factor analysis (MOFA) finds factors shared by several modalities and factors specific to one, and copes
  with samples missing a modality (**argelaguet2018**); it is SKINERGY's planned method (**koster2026**). The dashboard's
  Integrated analysis page combines distance spaces instead (equal weight per view, as multiple factor analysis), with
  three presets for SKINERGY's approaches: lesional site biology, systemic effects (skin with blood and plasma) and
  cross-disease.

## 8. Gaps SKINERGY can fill

- Treatment response with paired multi-omics before and during real-world treatment, in six diseases at once.
- CSU and CLE skin molecular data with response; MALDI-MSI of inflammatory skin disease at all.
- Shared and disease-specific mechanisms measured in one cohort, one protocol and one set of platforms.
