# Literature overview: skin and gut microbiome, ceramides and energy metabolism in MF / CTCL and psoriasis

Search: December 2026, by Claude (web search; PubMed, PMC, publisher and repository pages). Ordered by modality, then
disease, then strength of evidence. Every claim is paraphrased from the paper's abstract or results; directions are
those the authors report. The machine-readable version of the findings is `findings.csv` (shown in the dashboard),
the references are in `references.csv`; all were checked against PubMed or the publisher in December 2026
(`checked = partly` marks a reference that still needs that check).

How to read the evidence labels (also used in the dashboard):

| label | meaning |
|---|---|
| meta-analysis | pooled re-analysis of several cohorts |
| systematic review | trend across the studies of a systematic review, not pooled |
| several studies | the same direction in two or more independent cohorts |
| single study | one cohort; treat as a hypothesis |
| mixed | studies disagree |

Studies here: **2230** (CTCL / MF, skin and nostril microbiome, ceramides), **1947** (early MF and healthy volunteers,
skin and gut microbiome, ceramides; topical chlormethine), **1806** (psoriasis and healthy volunteers, skin and gut
microbiome, ceramides, energy metabolism in suction blister fluid and plasma).

---

## 0. Our own consortium (CHDR / LUMC / LACDR, NGID)

These are the closest references for the dashboard's data: same centres, same sampling (tape strips, swabs, blisters)
and in part the same studies.

- **rousel2024exd** – Lesional psoriasis has fewer ceramides in total, a changed class composition, more
  monounsaturated and shorter-chain ceramides than non-lesional and healthy skin; non-lesional skin looked like healthy
  skin. The ceramide changes correlated with barrier loss (TEWL) and were reproducible two weeks apart. 26 patients,
  10 controls, LC-MS of tape strips.
- **rousel2024jlr** – In a randomised, placebo-controlled trial (26 patients, 16 weeks) the lesional ceramide profile and
  barrier function moved to those of controls under guselkumab (anti-IL-23), not under placebo; longer chains rose and
  short chains fell, in step with lesion severity.
- **mergen2026** – First stratum corneum ceramide profiles in early-stage MF (21 patients, 10 healthy volunteers):
  lesions had impaired barrier function, a changed class composition and shorter ceramide chains. The changes moved
  toward healthy skin in patients who responded to chlormethine gel, together with lesion severity and local
  inflammation. Online ahead of print (Oct 2026).

---

## 1. Skin microbiome

### 1.1 MF / CTCL

Key messages
- *Staphylococcus aureus* is the best-studied link: superantigen-producing strains activate (malignant) T cells, and
  antibiotics reduced disease activity in advanced CTCL (**lindahl2019**). In sequencing studies of early MF the
  picture is less uniform: one shotgun study found *S. aureus* rising on plaques in a subgroup of patients with worse
  event-free survival (**licht2024**); other cohorts found low *S. aureus* in most samples (**harkins2021**) or no
  significant lesional vs non-lesional difference (**salava2020**).
- Commensals that compete with *S. aureus* (*Cutibacterium acnes*, *S. epidermidis*, *S. hominis*) are lower on lesions
  (**licht2024**) and on MF skin compared with healthy volunteers (**harkins2021**). *Corynebacterium* species were
  higher on MF / Sézary skin (**harkins2021**).
- Alpha diversity: lower on lesions but not significant (**licht2024**), no difference between lesional and
  contralateral skin in 39 patients (**zhang2022**). Beta diversity (instability) rose with lesion severity
  (**licht2024**).
- Within lesions, more erythema went with more *Staphylococcus*; pain and thick skin with less *Cutibacterium*
  (**zhang2022**). Note that this concerns local, lesion-level symptoms: the dashboard checks it against the local
  severity score (CAILS).
- Treatment: in responders to narrowband UVB, diversity rose and *S. aureus* and *S. lugdunensis* fell
  (**hooper2022nbuvb**); ionising radiation lowered pathogenic taxa and restored commensals (**chrisman2024**).
  Reviews: **jost2022**, **lyko2022**.

Papers
- **licht2024** – Shotgun metagenomics of 19 patch, 15 plaque and 31 non-lesional samples, 20 MF patients (15 early, 5
  IIB). Two patterns: patients whose plaques gained *S. aureus* (dysbiosis, lower diversity, shorter event-free survival;
  small cohort, wide interval) and patients whose plaques kept a balanced community with more anti-*S. aureus*
  commensals.
- **harkins2021** – Shotgun sequencing of matched sites in 4 MF, 2 Sézary patients and 10 healthy volunteers: shifts
  in commensal bacteria (*Corynebacterium* up, *Cutibacterium* down, rising from healthy to MF to Sézary), not in
  viruses.
- **salava2020** – 16S and whole-genome shotgun of patch-stage MF vs contralateral skin: no significant differences,
  large person-to-person variation.
- **zhang2022** – 16S of lesional and contralateral skin of 39 MF patients; symptom-specific signatures.
- **lindahl2019** – Prospective, 8 advanced-stage patients: aggressive transient antibiotics lowered disease activity
  and the malignant clone in lesional skin.
- **hooper2022nbuvb**, **chrisman2024** – longitudinal, treatment-related (phototherapy, radiotherapy).

### 1.2 Psoriasis

Key messages
- The most consistent result is more *Staphylococcus* (notably *S. aureus*) and less *Cutibacterium* on psoriatic skin
  than on healthy skin: a pooled re-analysis of 977 swabs from 6 studies (**chan2024**), a large standardised cohort
  (**chang2018**) and a systematic review (**yerushalmi2019**, trends: *Streptococcus*, *Staphylococcus*,
  *Corynebacterium* up, *Propionibacterium* down).
- Lesional vs non-lesional: Firmicutes up and Actinobacteria down, most marked in lesional skin, partly reversed
  during systemic treatment (**langan2019**). Non-lesional psoriatic skin is altered too (*S. aureus* enriched in both,
  **chang2018**).
- Diversity is inconsistent: lower in lesions in most studies (**yerushalmi2019**; ear sites in **tett2017**) but
  higher in **chang2018** and in a skin microbiome and metabolome study (**wu2025**, which also found
  *Corynebacterium* and *Staphylococcus* up and *Cutibacterium* down in lesions).

Papers
- **chan2024** – meta-analysis with one pipeline over all public datasets (341 lesional, 295 non-lesional, 341
  healthy swabs): *S. aureus* and *C. simulans* higher in psoriasis; *C. acnes*, *Lawsonella* and *S. warneri* higher
  on healthy skin.
- **chang2018** – 28 patients, 26 healthy subjects, 6 body sites; *S. aureus* promoted Th17 polarisation in mice.
- **langan2019** – 23 patients, 20 controls, 16S plus culture and mass spectrometry, followed during treatment.
- **tett2017** – shotgun, strain-level; few species-level differences, more *Staphylococcus*.
- **yerushalmi2019** – systematic review of 9 studies; genus-level results "less conclusive" than diversity results.

### 1.3 Nostril (CTCL)

- **hooper2022nasal** – Nasal communities of CTCL patients differed from controls at class and order level, but nasal
  *Staphylococcus* (also at species level) and alpha diversity did not; non-*Staphylococcus* genera rose with skin
  disease burden. Relevant to the 2230 nostril swabs. No healthy nostril samples are in our studies, so the dashboard
  cannot check these findings.

---

## 2. Gut microbiome

### 2.1 MF / CTCL

- **hooper2022gut** – 38 CTCL patients, 13 controls (16S): alpha diversity trended lower and was significantly lower
  in advanced CTCL; Actinobacteria (phylum) and *Anaerotruncus* lower in patients; Eggerthellaceae and Lactobacillaceae
  lower with high skin disease burden.
- **nguyen2024** – stool of 13 nbUVB-treated, 8 untreated patients and 13 controls: Lactobacillaceae and
  Erysipelatoclostridiaceae less abundant in CTCL; with treatment, phylogenetic diversity fell.
- Evidence is from one centre (Northwestern, Chicago); 1947 is one of very few other cohorts with gut data in MF.

### 2.2 Psoriasis

Key messages
- Across the systematic review (**sikora2020**, 10 studies): every study found an altered gut microbiome; lower
  Bacteroidetes and higher Firmicutes in at least two studies; alpha diversity unchanged in half of the studies, beta
  diversity changed in all.
- Lower diversity in some cohorts (**hidalgo2019**, **scher2015**), and lower in moderate-to-severe than in mild
  psoriasis (**deicas2020**).
- Genus level is inconsistent: *Bacteroides* lower (**codoner2018**, **deicas2020**); *Faecalibacterium* higher in some
  cohorts (**deicas2020**, **zhang2021**) although it is often described as a depleted anti-inflammatory genus;
  *Akkermansia* higher in one psoriasis cohort (**codoner2018**) and lower in psoriatic arthritis (**scher2015**).

Papers
- **scher2015** – 16 PsA, 15 psoriasis, 17 controls; both patient groups less diverse.
- **codoner2018** – 52 patients vs the Human Microbiome Project; enterotype 2 linked to bacterial DNA in blood.
- **hidalgo2019** – 19 patients, 20 controls (same region).
- **chen2018** – 32 patients, 64 matched controls: Firmicutes up, Bacteroidetes down.
- **huang2019** – 35 patients, 27 controls: Firmicutes and Bacteroidetes inverted; severe psoriasis differed from
  mild psoriasis and from controls.
- **deicas2020** – 55 untreated patients, 27 controls; a Psoriasis-Microbiome Index.

---

## 3. Ceramides (stratum corneum)

### 3.1 MF

- **mergen2026** is, as far as we found, the only stratum corneum ceramide study in MF (see section 0): shorter chains
  and a changed class composition on lesions, normalising in responders to chlormethine.
- Related: the lesional barrier is impaired in CTCL (increased TEWL, reviewed in **lyko2022**).

### 3.2 Psoriasis

Key messages
- Less ceramide in lesional skin (**rousel2024exd**, **koyano2010**), and a shift in classes: sphingosine-based NS and
  AS up; phytosphingosine (NP, AP), acyl-ceramides (EOS, EOH, EOP) and NH, NdS, AH down (**koyano2010**; scale
  ceramides: **motta1993**, ceramide 1 = EOS lower in plaques with higher TEWL: **motta1994**).
- Shorter chains and more monounsaturated ceramides in lesions (**rousel2024exd**), normalising under guselkumab
  (**rousel2024jlr**).
- Non-lesional skin: like healthy skin in the LC-MS study (**rousel2024exd**), but lower ceramides also in uninvolved
  skin in **koyano2010**: mixed.

### 3.3 Related: atopic dermatitis

- **janssens2012** – non-lesional atopic skin: more very short-chain ceramides, an aberrant lipid organisation and a
  worse barrier, in step with disease severity. From the Leiden group (Bouwstra lab) that co-authored the
  consortium's ceramide papers above.

---

## 4. Energy metabolism (succinate, fumarate, malate, isocitrate)

### 4.1 MF / CTCL

- No published measurements of TCA-cycle intermediates in MF skin, blister fluid or plasma were found. Cell-level
  reviews discuss the metabolism of malignant T cells (Sézary cells: **cherfan2024**). The dashboard therefore shows
  the psoriasis and vitiligo findings for MF, marked as related.

### 4.2 Psoriasis

- TCA intermediates are higher in psoriatic skin: succinate, fumarate and citrate in skin samples of 29 patients vs 31
  controls (**wu2025**); citrate rose with PASI and BSA in lesional biopsies and worsened psoriasis-like disease
  in mice (**zhu2026**).
- In blood, alpha-ketoglutarate was higher in a small serum pilot (**armstrong2014**).
- The lesional metabolome mostly reflects proliferation; non-lesional skin resembles healthy skin (**pohla2020**,
  biopsies of 20 patients, 19 controls).
- Context for fumarate: fumaric acid esters (dimethyl fumarate) are an approved systemic treatment of plaque psoriasis
  (**mrowietz2017**); exogenous fumarate is therefore a possible confounder in treated patients.

### 4.3 Related: vitiligo

- **kang2026** – suction blister fluid from lesional vitiligo skin contained more succinate than non-lesional; succinate
  activated CD8+ T cells through SUCNR1 and made keratinocytes secrete CXCL9 / CXCL10. The closest published analogue of
  the 1806 blister design.

---

## 5. Gaps that our studies can fill

- Ceramides in late-stage MF (2230) and their relation to the skin microbiome: no published data.
- Gut microbiome in early MF with healthy controls from the same study (1947): only one other centre has published.
- TCA intermediates in suction blister fluid in psoriasis, paired lesional / non-lesional with plasma (1806): no
  published data; the vitiligo study is the only blister-fluid precedent.
- Nostril microbiome in a person sampled in both 2230 and 1947.
- Links between modalities (e.g. *S. aureus* and ceramide chain length, both tied to barrier function): proposed in
  reviews, not measured in the same patients.

---

## How to add a paper

1. Add the reference to `references.csv` (a key like `author2026`; `checked = yes` only when authors, journal, volume
   and DOI were checked against the publisher or PubMed).
2. Add each directional finding to `findings.csv` (see `README.md` for the columns), and a paragraph here, in your own
   words.
3. Run `python literature.py` (checks both tables) and the tests.
