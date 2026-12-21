# Skin multi-omics dashboard (studies 2230, 1947, 1806)

Skin microbiome, gut microbiome, energy metabolism and ceramides in one Streamlit app, plus an
integrated page that compares and combines their ordination spaces. A study does not need to have
every modality.

## Run

**Windows (myDRE), no coding:** double-click **`Start dashboard.cmd`** in this folder (or a shortcut to it:
right-click > *Send to* > *Desktop (create shortcut)*). The first time it builds the dashboard's own Python
environment for your Windows account in `%LOCALAPPDATA%\venvs\<this folder>` (a few minutes; it needs Anaconda for
the Python and pip's internet access); after that it starts in seconds. It opens the dashboard in the browser; close
the black window to stop it. It installs `requirements-lock.txt` (the versions of `uv.lock`, made with
`uv export --frozen --no-hashes --no-dev --no-emit-project -o requirements-lock.txt`) and installs again after a
`git pull` that changes it. To rebuild, delete that environment folder. Details: `launch\start-dashboard.ps1`.

From a terminal:

```bash
pip install -r requirements.txt
streamlit run app.py
```

Open **Data setup**. By default it scans the data drive (`Z:\`, see below) and lists every data file;
click **Load** behind a file (or **Load all**). **Manual loading (paths or uploads)** switches to the
old form with paths and **Load data**; "Try with synthetic demo data" there loads a made-up data set
(also: `python make_demo_data.py demo_data`). A made-up copy of the data drive, shaped by `demo_spec.toml`:
`python make_demo_data.py demo_drive --drive` (point Data setup at the `demo_drive` folder).

## Automatic loading from the data drive

The drive (default `Z:\`; change it on Data setup or set `MULTIOMICS_DRIVE`) holds one folder per study,
named `CHDR<study number>...` (e.g. `CHDR1806_SKINERGY_PSORIASIS`, `CHDR2230_SKINERGY_CTCL`); the study
number is taken from the folder name. Each study folder has

```
CHDR1806_SKINERGY_PSORIASIS/
  metadata/                  every metadata file (.csv/.txt/.tsv/.xlsx) is read
  processed/<modality>/...   data files, also in subfolders (up to 4 levels)
```

- **Every data file is listed** (Excel: every sheet), with the modality recognised from its **content**:
  a Biotaviz tree (`#class`, `class id`, rows `phylum - Bacillota` ...) = microbiome;
  succinate / fumarate / malate / isocitrate columns = energy metabolism; a ceramide column or ceramide
  names (`Cer[NS]`, `Cer 34:1;O2` ...) = ceramides. The folder name is not used, so the modality folders
  can have any name. Change the modality or part in the list if it is wrong; "skip" files are not loaded.
  The modalities, and how each is recognised and loaded, are in `modalities/` (one file each; a new modality is
  a new file there, see `modalities/README.md`).
- **New data comes in through the drive only**: put its data and metadata files in a study folder as above (a new
  `CHDR<study>_...` folder for a new study). A new study of a known modality loads at once (Data setup says it is
  not in `studies.toml` yet); files of a new modality are listed as not recognised until it is added.
  `intake.py` lists what is new and drafts the `studies.toml` block and dataset cards (`intake/README.md`).
- **Skin or gut** is taken from the metadata `site` of every sample (the sample columns of a Biotaviz
  file are metadata `sample_id`s). The file name (`skin`, `swab`, `gut`, `faeces`, `FC`, `stool` ...) is
  only a check: a sample whose metadata site disagrees with its file name is flagged. Energy: "blister"
  or "plasma" from the file name (blister by default); change it in the list if needed.
- **Biotaviz**: only the rows of the chosen taxonomic rank are used (higher rows are sums); reads are
  divided by the root total, and the reads of the root not assigned at that rank become "Unclassified".
- **Nothing is loaded until you click Load.** Loaded files stay loaded when you switch pages; changing
  a file on the drive (or the rank, modality or part) reloads after the next click / **Rescan**.
- **Metadata of the loaded studies.** Every data file has its own metadata file. When you click Load, one
  metadata file is picked for **every data file of the studies loaded**, also for the modalities that are not
  loaded: of the newest version of each file (`_V2` over `_V1`, same name otherwise), a file that holds sample
  ids of the data file wins over one that holds none; of the files that hold about as many of its ids (copies,
  e.g. a corrected file saved under a new name), the most recently modified; then the most similar name (study
  number, skin / gut / blister / plasma). When more than one file holds a loaded data file's ids, "To check after
  loading" says which is used and which not. These files are combined per study, so that what one modality's metadata
  lacks (a stage, a skin type, a global severity) comes from another's, matched on patient, site and timepoint:
  loading only the energy files still gives their samples the group, stage and scores of the skin metadata.
  Data setup > "Metadata files" shows the file picked per data file, how many of its sample ids it holds and which
  other files hold them; "Check every sample against the metadata file" names, for every sample, the file its
  local and global severity were read from (its own row, or the rows of its visit).
  No other metadata (reference table, mapping table) is looked for. The combined table is kept in memory only
  (downloadable as CSV on Data setup; no file is written). Visit codes found only in the metadata of a modality
  that is not loaded are proposed per metadata file, so they are not mixed with another file's codes. Rows are combined on `study + sample_id` (`LCAB_ID` also
  counts as sample id; rows without a sample id: study + subject + site + lesion status + timepoint). A
  file can add rows and fill blanks of another file. Where files disagree on a value, **the file in the
  study's own CHDR folder wins** (if those files agree among themselves); otherwise the value is left
  missing. Rows without a `study` column get the study of their folder. A patient written differently in
  two metadata files of a study (`200_AN` in the energy metadata, `200` in the clinical metadata) is linked
  by number to the spelling of the file that has the group (listed as "patient id").
- **Microbiome sample names**: the Biotaviz sample columns are matched to the metadata `sample_id`; if
  they are not there, to the metadata column that holds them (e.g. a sequencing id column). Skin or gut
  comes from the metadata `site` (`skin` / `gut`), else from words in it or in `sample source` (swab,
  faeces ...), else from the part chosen in the list.
- **Energy metabolism sites** come from the metadata column `sample source`, matched by `LCAB_ID`:
  `blister perilesional` = lesional, `blister non-lesional` = non-lesional, `blister` = healthy volunteer,
  `plasma` = plasma. One file with both blister and plasma rows is split by it. A `Site` column in the
  data file itself is still used if it is there. A blister without a lesion score, skin type or body site
  in its own metadata row takes them from the skin row of that site and visit.
- **Discrepancies** are listed after loading (Data setup > "Metadata discrepancies", filterable,
  downloadable as CSV): values that differ between metadata files, group / stage that differ within a
  patient, global severity that differs within one visit, patient ids linked across files, microbiome
  samples whose study folder or file name contradicts the metadata, and samples in two files (the first
  file is used).
- Files that need extra packages: `.xls` needs `xlrd`. Emu per-sample TSV folders are not listed; use manual
  loading for those.

Default paths can be set in `views/data_setup.py` (`DEFAULTS`) or with the environment variables
`MULTIOMICS_DATA_ROOT`, `MULTIOMICS_METADATA` (the metadata file; `MULTIOMICS_CLINICAL` still works),
`MULTIOMICS_CERAMIDES`, `MULTIOMICS_ENERGY_BLISTER`, `MULTIOMICS_ENERGY_PLASMA`.

## Input files

| Modality | Source |
|---|---|
| Metadata (all modalities) | Drive: one metadata file per data file of the loaded studies (newest version, in the `metadata/` folders), combined per study (see above). Manual: ONE metadata file, `meta_data_all_complete.csv` (blank: the one in the sequencing folder); an uploaded file is deleted again after loading |
| Skin and gut microbiome | Drive: Biotaviz Excel / text files. Manual: filtered Emu tables plus `meta_data_all3_new.csv` |
| Ceramides | Long table (`study, subject, occ, location, ceramide, value`), wide (one column per ceramide), or one row per ceramide and one column per sample (subject, visit and site from the metadata file, by sample id) |
| Energy metabolism (1806) | Blister fluid and plasma: `LCAB_ID, Subj_ID, Sampling_time, Succinate, Fumarate, Malate, Isocitrate`. Drive: the site from the metadata `sample source` (by `LCAB_ID`). Manual: the blister file has `Site` (lesional / non-lesional) |

Text files may be tab-, semicolon- or comma-separated, with decimal commas or points; Excel also works.
Column names are matched through the alias list in `datasets.py` (`COLUMN_ALIASES`).

Energy metabolism files: **only the metabolites in `energy_loader.METABOLITES`
(succinate, fumarate, malate, isocitrate, citrate) become features.** Other numeric columns (e.g. `Age`,
`Weight`, `Dilution`, `Run order`) are not analysed and are listed in the loading notes. The names are
matched case-insensitively, ignoring spaces, `-`, `_` and a unit in brackets. To add a metabolite, add its
name to `METABOLITES` in `energy_loader.py`.

## Metadata: the single source for every dataset

Group, stage / severity, PASI, global severity, local severity, skin type, body site and treatment come
**only** from the metadata file, for every dataset. The treatment is the patient's study treatment (column
`treatment`, or `therapy`, `study_treatment`, `treatment_arm`, `intervention`, `study_drug`; several values of one
patient are joined, e.g. after a switch); healthy volunteers and observational studies have none. Columns like these in a ceramide or energy file (`group`, `stage`,
`pasi`, `global_severity`, `local_severity`, `region`, `region_location` ...) are ignored; the loading
notes list them. The microbiome samples are rows of the metadata file. A sample of another dataset is
matched to a metadata row:

1. **by sample id**: the table's `sample_id` / `LCAB_ID` / `sample` column equals a `sample_id` of the
   metadata file (same study), or else
2. **by study + patient + site + timepoint**, and for a patient with several lesions at that visit also
   by **lesion number**: lesion 1 (code X1 / L1, or a lone lesion code) is the most severe lesion of that
   visit in the metadata file (highest `local_severity`), lesion 2 (X2 / L2) the less severe one. A
   lesional sample without a lesion code, of a patient with several lesions at that visit, gets no local
   severity (noted).

Patient-level fields (group, severity, PASI, treatment) need only the patient; the global severity is the value of
that visit (study + patient + timepoint) in the metadata file. The timepoint of a metadata row is the
mapping of the microbiome timepoint labels (same file); labels no microbiome sample uses appear in the
timepoint table as "Metadata file". Data setup > "Check every sample against the metadata file" shows,
for every sample, how it was matched and which metadata row it got.

## How samples are matched

Samples of different modalities are matched on **study + patient + timepoint**. Sites (lesional,
non-lesional, healthy, nostril, gut, plasma) are never averaged: each is its own view.

- **Healthy volunteers** have the site `healthy` for their skin samples (and blister fluid), in every
  dataset. They are the healthy reference in the lesional and in the non-lesional comparisons (and in
  pooled). When the label says which patient site a healthy sample matches (HV_TL / HS = target site,
  HV_NL = non-lesional) it is only used for that site. A volunteer's nostril, gut and plasma samples
  keep those sites.

- **Patient = study + number.** A number is only compared within its own study: patient 27 of 2230 and
  patient 27 of 1947 are two patients, even if they are the same number. A patient in two studies carries a
  number of each after the study's prefix (`1393_901_1394_902` = 2230 patient 901 = 1947 patient 902); each study
  uses its own number, and an id with only another study's number is never linked to a patient of this study.
  The prefixes (study number and protocol number) are in `studies.toml` (`id_prefixes`).
- **A person in two studies.** Such an id (in the metadata `subject` or NGID observation unit) also links the two
  study patients to one person (Loading notes: "person(s) are in more than one study"). Analysed per study (the
  default) nothing changes. When studies are pooled ("pooled, adjusted for study", Compare by: study, the
  Integrated page), the person's samples are permuted together, and exchanged only with persons of the same
  studies, so one person is never counted as two independent patients. Ids that link two patients of the same
  study contradict each other and are not linked (listed in the notes).
- **Patient.** Ids are trimmed and `12.0` / `012` become `12`. When a table writes the subject
  differently from the metadata file (`902_XY` vs `902`), the rule that matches most patients of a
  study is used and reported in the loading notes on the Data setup page ("To check after loading" when not
  every patient is linked).
- **Timepoint.** Every file keeps its own labels. On the Data setup page each label is assigned to
  `baseline`, `mid`, `mid2` (a second visit between mid and follow-up, e.g. 1947 `visit2.1`),
  `follow-up` or `follow-up2` (a second visit after follow-up, e.g. 1806 energy `112`). The proposal takes the earliest label of a study as baseline and
  the latest as follow-up; a blank or `nvt` label is baseline. Edit the table where the proposal is
  wrong (a file with only two of three visits cannot be read automatically) and click
  "Apply timepoint mapping". Your choices are saved in `timepoint_map.csv` next to `app.py`.
- **Group, severity, PASI** come from the metadata file (see above); a patient who is not in it is
  "unspecified".

## Zero and missing concentrations

A zero is read as "below the detection limit", not as a concentration of zero. By default zeros and
missing values are left out: every ceramide or metabolite is analysed on the samples that have a
value, and whole-profile distances use the features two samples have in common. The sidebar of the
lipidomics and energy pages offers imputation instead: half of the smallest measured value (for values
missing because they are low) or k-nearest neighbours (for values missing by chance). The choice also
applies on the Integrated page. Ceramide class fractions and the mean carbon number always count a
non-detected ceramide as zero.

## Ceramide names

Class and carbon number are read from the name (`NS_C34`, `CER[NP] C44`, `Cer(d18:1/24:0)`). The carbon
number is used as written; it must mean the same thing for every ceramide in the file.

## Pages

- **Data setup** opens, once data is loaded, with an overview: a card per study (disease, patients per group,
  timepoints, modalities), patients per study / group / modality (hover: per timepoint and site), and patients per
  combination of modalities. Loading notes: **"To check after loading"** lists only what needs a look (data left
  out, values that disagree, something not found, patients not linked); notes that only say a step went as it
  should (rows read, samples matched, design rules applied) are under "All loading notes", closed. Which notes are
  routine is listed in `loading_notes.py`; any other note is shown. The modality pages show only the notes to
  check. "Metadata discrepancies" appears only when there are any.
- **Literature tab** on every single-modality page: published findings for the loaded diseases (from
  `literature/findings.csv`; related diseases where there are none), each with a descriptive check against the
  selected samples (not a test). The readable overview is `literature/overview.md`.
- **Skin microbiome / Gut microbiome**: composition, alpha diversity, PCoA, single taxa, and the
  permutation statistics of `skin_engine.py`.
- **Lipidomics (ceramides)**: class composition, chain-length distribution, single ceramides, PCA,
  and the same statistics on ln concentrations and on summary indices (class fractions, mean carbon
  number).
- **Energy metabolism**: the same per metabolite, separately for lesional blister fluid, non-lesional
  blister fluid and plasma, plus ratios. Blister fluid is taken at a lesional (perilesional) and a
  non-lesional site of every patient (the `Site` column of the blister file: L / NL, lesional /
  perilesional / non-lesional ...), compared within patient (Compare by: site, and the paired plot).
  Healthy volunteers have one blister without a site label: site `healthy`, the reference for both.
  A patient's blister without a label is kept apart as "blister (patient, no site label)". Without a
  `Site` column all blisters stay one site, "blister".
  Ratios you define (for example succinate / fumarate) are added as summary indices.
- **Response / Cross-disease / Subtypes tabs** (every single-modality page where they apply; exploratory, on all
  samples of the dataset): responders against non-responders (response per patient from the disease's score and
  rule in `studies.toml`, per treatment when the metadata has one, none for an observational study such as 2230;
  features at baseline and their change, Mann-Whitney U with Benjamini-Hochberg q);
  each disease against healthy volunteers and which features are shared, specific or opposite between diseases;
  clusters of patients (k-means on principal components) and how they relate to disease, severity and response.
- **Batch tab** (single-modality pages with more than one study, or a sequencing-run / plate column): whether a
  factor is confounded with the study or run (Cramér's V), how much the study explains among healthy volunteers
  and among all samples (PERMANOVA R²), the distance of persons in two studies, the features that differ most
  between the studies' volunteers, and an ordination as measured, centred on each study's own controls, or
  ComBat (pictures only, and only where every study holds every group). The rules the dashboard follows for batch
  are listed on the page **Batch & public data**.
- **Public data tab** (skin and gut microbiome, ceramides, metabolites): the project's studies positioned in open
  research data from `Z:\PUBLIC_REFERENCE\` (built outside myDRE, see `reference/README.md`). Only differences within
  a cohort are compared (patients against their own controls, lesional against non-lesional skin of the same
  persons): effect per cohort with 95% CI and the public cohorts pooled (forest plot), whether the project's
  effects are as in public data, percentiles of each cohort's own controls, similarity of effect profiles, and an
  ordination before and after centring on each cohort's controls. The demo data has a synthetic reference.
- **SKINERGY drafts** (`docs/skinergy.md`): pages for transcriptomics, proteomics, lipidomics, plasma metabolomics,
  MALDI-MSI and spatial cell-type tables appear when such data is loaded. Their loaders are drafts, tested on the
  synthetic drive of `make_demo_skinergy.py` only.
- **Integrated analysis**: ordinations of several spaces side by side, coloured by any metadata
  variable or by a variable of another modality; Procrustes and Mantel tests between spaces; a
  combined space of several modalities that can be saved and compared with the others. The **Integration
  approach** presets select the views of SKINERGY's three approaches: lesional site biology, systemic effects
  (lesional skin with blood and plasma), cross-disease (coloured by group).
- **Overlap & added value**: what two modalities of the same lesion (default: ceramides and the skin microbiome)
  explain of local severity, global severity, lesional against non-lesional skin and response: each alone, both
  together, the part they share and the part only one has (commonality analysis on out-of-fold R²), and how much
  the second explains of what the first leaves (cross-fitted residuals, permutation of whole patients). Ridge
  regression with the penalty chosen by cross-validation inside the training patients; outcome and features
  within study. Also how much of one block's variation the other predicts (no outcome), the residual as colour on
  the second block's PCoA (study, site and skin type are labels only) and along its own axis (partial redundancy
  analysis), and the features that carry it.
- **Subset explorer**: pick the samples of one dataset, narrow them down with criteria (for example
  local severity = 8, or disease group is MF), then (1) plot that dataset as an ordination of the
  selected samples coloured by any variable, or (2) plot two variables against each other. A variable
  can be metadata or a taxon / ceramide / metabolite of any dataset (relative abundance, CLR or
  present yes / no); a variable of another dataset is matched on patient and timepoint.

## Severity scores and colours

- **Severity / stage** (text): MF stage, or mild / moderate / severe from PASI. Default colours, blue
  (mildest) to red (most severe); healthy volunteers are always green. The stage is that of the sample's visit:
  it can rise over the visits but never fall (a lower stage after a higher one keeps the higher one and is
  listed in the loading notes; order: `stage_order` in `studies.toml`). A visit without a stage has that of the
  last earlier visit with one.
- **Global severity** (number): the `global_severity` column of the metadata file (PASI for
  psoriasis, mSWAT for MF), the score of one visit, so every timepoint keeps its own value. A sample matched to a
  metadata row (by sample id, or patient + site + timepoint) keeps that row's value. Any other sample of
  that **study, patient and timepoint** gets the visit's value when all rows of the visit agree;
  otherwise it is missing (nothing is averaged or maximised; the loading notes list such visits).
  A 0 on a patient's non-lesional row (skin, nostril, blister, plasma, gut) while the lesional rows of that
  visit have a score is ignored: that sample gets the visit's score.
  Healthy volunteers have 0 (and stay green in the plots). When timepoints are averaged per patient,
  the patient's global severity is the mean over those timepoints.
- **Local severity** (number): the `local_severity` of the matched metadata row (see "Metadata: one
  file"; CAILS for MF, the lesional (local) PASI score for psoriasis), a property of a lesion, so only lesional
  samples have it.
- **Check:** Data setup > "Check every sample against the metadata file" lists, per sample of every
  dataset, how it was matched, the value in the matched metadata row next to the value the app uses,
  and flags differences. The status line names the metadata file that was read.
- Sidebar, **Plots > Colour points by**: stage (default), local severity, global severity, or both
  (fill = local, outline = global). Scores run blue (lowest) to red (highest) with a colour bar,
  healthy stays green, samples without a value are grey. It applies to the box plots, ordinations and
  paired plots of the page. Studies that use different scales share one colour bar: select one study.

## Files

```
app.py               navigation (one page per dataset of every modality)
modalities/          one file per modality: recognition, parts, loader, its dataset(s) and page (see its README)
discovery.py         drive scan (recognition by modalities/), combining metadata files
views/               one file per page (+ _common.py, _omics.py shared helpers)
datasets.py          common data model, matching of patients / sites / timepoints
load_studies.py      microbiome loader
ceramide_loader.py   ceramide name parsing and summary indices
energy_loader.py     energy-metabolism loader and ratios
skin_engine.py       permutation statistics (microbiome pages; reused by analysis.py)
skin_plots.py        figures of the single-modality pages
analysis.py          statistics and figures for ceramides and metabolites
integration.py       views, distances, combined spaces, Procrustes / Mantel / association tests
explore.py           variables and criteria of the Subset explorer
make_demo_data.py    synthetic demo data (manual layout; --drive: a data drive from demo_spec.toml)
make_demo_skinergy.py synthetic SKINERGY-like drive (study 9001): every draft modality, invented effects
omics_loaders.py     DRAFT loaders for SKINERGY's modalities (assumed formats in its header)
signatures.py        gene / protein signature scores (type 2, IL-17, interferon, B cell, barrier ...)
response.py          response per patient (studies.toml rules); responders vs non-responders
crossdisease.py      each disease vs healthy volunteers; shared, specific and opposite features
subtypes.py          clusters of patients (candidate endotypes)
added_value.py       overlap and added value of two modalities for an outcome (ridge, cross-fitted residuals)
batch.py             batch effects: confounding, study effect, bridges, stratified tests, ComBat (pictures only)
reference.py         the public reference: reading, harmonising, positioning within cohorts
reference/           build_reference.py and sources.toml: build PUBLIC_REFERENCE outside myDRE (see its README)
make_demo_reference.py synthetic public reference for the demo and the tests
literature.py        published findings per modality and disease, and the descriptive check against the data
literature/          overview.md, skinergy.md (literature overviews), findings.csv, references.csv (see literature/README.md)
overview.py          Data setup overview: study cards, patients per study / group / modality, modality overlap
loading_notes.py     which loading notes are routine (hidden under "All loading notes") and which to check
demo_spec.toml       what the demo drive looks like: rounded values only (see its header, tasks/0002)
studies.toml         the rules per study and disease (timepoints, id prefixes, diseases); study_config.py reads it
guards.py            privacy checks for files that may leave myDRE (no ids, dates, file names or paths)
cards.py             dataset cards for new data: draft from a file, check (see intake/README.md)
intake.py            what is new on the drive: studies.toml blocks for new studies, card drafts for new modalities
intake/              one dataset card per new dataset; example/card.toml from the demo drive; FAIR.md
fair_isa.py          optional ISA-Tab copy of a NEW dataset, on request, to output\ (the dashboard never reads it)
vocabulary.toml      checked ontology terms for the ISA-Tab copy
AGENTS.md            rules for the coding agents
docs/                study_design.md (facts about the studies), decisions.md (choices made and why),
                     skinergy.md (the plan for SKINERGY's data)
tasks/               one file per change, with its report (see tasks/README.md)
tests/               tests on synthetic data: hermes\python.cmd -m pytest tests
```

## Method notes

- Single-modality pages: all timepoints are selected by default and nothing is mixed: one unit is one
  patient at one site and one timepoint, and comparisons between patients are made per timepoint
  ("Timepoints are: averaged per patient" gives the patient mean instead). Timepoint comparisons are
  paired within patients.
- Healthy volunteers who were sampled at one timepoint only are not tied to that timepoint: their
  sample is the healthy reference at every timepoint, in the plots and in the statistics (so the same
  volunteers appear in the baseline, mid and follow-up comparisons).

  | Compare by | Design |
  |---|---|
  | severity, group, study, skin type | between patients, per site and per timepoint |
  | timepoint | paired within patient, per site |
  | site (lesional vs non-lesional skin or blister fluid, nostril, blister vs plasma) | paired within patient, per timepoint |
  | local severity (lesional samples) | as a score: between patients (most severe lesion) and within patients with two lesions (more vs less severe) |
- A patient with two lesions at a timepoint: the most severe one (highest local severity) is used
  wherever one lesion per patient is needed; "keep both lesions" shows both in the plots.
- Integrated page: one unit is one sample, of one patient at one timepoint, and every site is its own
  view; nothing is averaged. "Patients with two lesions" (sidebar): the most severe lesion only (L1,
  default) or both, with L2 as a point of its own that is matched only to L2 samples of other
  modalities (a visit-level variable such as gut, plasma or non-lesional skin still colours it).
  Permutations move whole patients, so the timepoints and lesions of a patient are never treated as
  independent.
  A variable that changes within patients (timepoint, a metabolite) is tested within patients.
- Combined space: `D² = mean over views of (D_k / s_k)²`, with `s_k` the root-mean-square distance of
  view k, so every view carries the same total variance.
- All p-values are permutation p-values; q-values are Benjamini-Hochberg unless changed in the sidebar.
- Subset explorer: the p-values under the two-variable plot (Spearman, Mann-Whitney, Kruskal-Wallis)
  treat every sample as independent. They are a rough guide when a patient contributes several samples.
- Batch: groups are compared within a study, never across studies. Patients against healthy volunteers uses the
  volunteers of the patients' own study only (literature check, cross-disease, severity factor); a study without
  them (2230) is compared through lesional against non-lesional skin of the same patients. Responders and severity
  correlations are computed per study and combined (Stouffer, weighted by size). See `batch.py`.
- Results are exploratory. Tested on synthetic data only.
