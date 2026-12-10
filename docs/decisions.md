# Decisions

Choices made on purpose, newest first, each with the reason. Agents: do not undo or "fix" one of these; if a task
seems to need that, stop and ask the maintainer. To change a decision, add a new entry that replaces it, and say
so in the old one.

## 2026-12-10: ceramide tables with one column per sample (task 0009)

- **A ceramide x sample table (ceramides as rows, one column per sample) takes subject, visit and lesion status
  from the metadata file, matched by sample id** (the column name against the metadata's sample identifier, case
  and separators ignored when that is unique). A `subject` row in the table is not used. *Why:* that row holds the
  file's own short numbers, which are not the metadata's patients; the sample id is the link that holds in all
  three studies, as for the skin and gut microbiome. A sample column without a metadata row is left out with a
  note (count), never given a guessed subject. Long tables and tables with ceramides as columns and a subject
  column load as before; the timepoint of those still comes from their own column.
- **A metadata file with 'backup' in its name is never used** (maintainer). It is left out when the drive is scanned,
  with a routine note naming it. *Why:* a backup copy of the 1806 lipidomics metadata was the most recently modified
  file holding a data file's ids, so its rows were used (tasks/0006 report); the 2026-12-07 rule (most recently
  modified first) still holds for the other files.
- **The ceramide sample columns are matched on the metadata's sample identifier, else its sample name.**
- **A tape strip is a skin sample of the metadata** (sample_source 'tape strip'), like a swab. *Why:* its local
  severity had been dropped (kept only for skin and blister rows), and a healthy volunteer's tape strip coded
  'HS' had no lesion status (2026-12-08 rule for healthy skin).

## 2026-12-07: where a global severity comes from

- **Every used local and global severity names its metadata file** (Data setup > Check every sample: "used comes
  from": this sample's own row, or the rows of its visit). *Why:* the maintainer saw values that seemed to come
  from another file than expected; with several files combined per study, the source has to be visible.
- **Of the files that hold about as many of a data file's ids (90%), the most recently modified is used**, before
  name similarity; a note to check names the others. *Why:* a corrected metadata file saved under a new name next
  to the old one was a tie on name, and the old file (first in alphabetical order) won, so its values were used.

## 2026-12-02: the combined metadata of a study

- **One metadata file per data file (the newest version), for every data file of the loaded studies, combined
  per study** (maintainer). Replaces "one metadata file per loaded data file" (2026-11-30). *Why:* the metadata is
  the combination of all files; one modality's file need not hold everything (stage, skin type, scores), as long
  as the combination does. Loading only the energy files of 1806 used only the blister and plasma metadata, so
  what the skin metadata holds was missing. Only the newest version of a file is a candidate, so an older copy
  never disagrees with the newer one.
- **A sample matched on patient, site and timepoint is matched**; only samples that cannot be matched (or used)
  are shown in "To check after loading" (maintainer). The note on how many of a data file's sample ids its own
  metadata file holds is gone: the loaders report the samples that cannot be matched to the combination.
- **Visit codes only in the metadata of a modality that is not loaded are proposed per metadata file.** *Why:* one
  proposal over the codes of several files put two visits on one timepoint, which made a visit's global severity
  disagree.
- **A stage that differs between visits is no discrepancy** any more (it may rise; checked per visit, 2026-12-01).
  **A patient id linked across files is a match, not a discrepancy:** the discrepancy list shows only values that
  disagree.

## 2026-12-02: show only the loading notes worth a look

- **Data setup and the modality pages show only notes that need a look**; routine notes (rows read, samples
  matched, design rules applied, "35 of 35 linked") are under "All loading notes" (closed). *Why:* the maintainer
  asked for less noise; on the demo drive 38 of 39 notes were routine, so the one problem was easy to miss.
  `loading_notes.py` lists the routine notes by pattern; anything else (a new or changed message) is shown, so
  nothing is hidden by accident. A count like "30 of 35 linked" stays visible.
- The ignored 0 global severity (the maintainer's rule) counts as routine: it is known and handled.

## 2026-12-01: stage per visit, and a 0 global severity next to a lesional score

- **A stage is per visit, and never falls** (maintainer: IA to IB is possible, IB to IA never). A lower stage after
  a higher one keeps the higher one and is listed in the notes. *Why:* a stage was one per patient (the first in
  the file), which hid progression; a fall can only be an error in the metadata, and the earlier stage is the one
  the patient reached.
- **A global severity of 0 on a non-lesional row is ignored when the lesional rows of that visit have a score**
  (all non-lesional rows: skin, nostril, blister, plasma, gut). *Why:* the global severity is one score per visit;
  the 0 made the visit's rows disagree, so samples matched only to the visit got no score.

## 2026-12-01: preparing for SKINERGY (docs/skinergy.md)

- **Loaders for SKINERGY's modalities are drafts** (`omics_loaders.py`, `modalities/` with `draft=True`): written
  from the protocol and common export formats, tested on synthetic files only. A draft page appears only when its
  data is loaded. *Why:* the data and its formats do not exist yet; the first real file will show what to change.
- **Response follows established thresholds, configurable per disease in `studies.toml`** (EASI-75, PASI-75,
  IHS4-55, UAS7 at most 6, CLASI-50, mSWAT -50%), until SKINERGY's own definitions (protocol Appendix S1) are known.
  *Why:* one place to change them; the literature's definitions are what SKINERGY will most likely use.
- **Integration: distance spaces, not MOFA.** The three SKINERGY approaches are presets on the Integrated analysis
  page. *Why:* MOFA needs a package that is not installed in myDRE; the spaces already handle missing modalities.
  MOFA can be run beside the dashboard on the same loaded data.
- **Subtypes: k-means on the most variable features, centred, at least 3 patients per cluster.** *Why:* z-scoring
  every gene let noise dominate, and the best silhouette chose clusters of one patient.
- **1806 `111` / `112` and 1947 `61` / `62` are confirmed as two visits** (follow-up / follow-up2, mid / mid2).
- **Treatment is a patient-level metadata field; an observational study gets no response.** The metadata's
  `treatment` column (SKINERGY will have one) is carried to every dataset like the group; the Response tab works per
  treatment. 2230 is `observational = true` in `studies.toml`. *Why:* in a study without a study treatment a change
  of score is the natural course, and responders to different treatments can differ for that reason alone.

## 2026-12-01: timepoints and scores

- **1947 skin microbiome: `visit2` is mid, `visit2.1` is mid2**, a timepoint of its own between mid and follow-up
  (for now). *Why:* the two visits are different visits; as both "mid" they were averaged per patient.
- **Severity scores:** psoriasis global PASI, local the lesional (local) PASI; MF global mSWAT, local CAILS.

## 2026-12-01: energy metabolism features

- **Only the metabolites in `energy_loader.METABOLITES` become energy features** (succinate, fumarate, malate,
  isocitrate, citrate). Other numeric columns (age, dilution, run order ...) are left out and listed in the loading
  notes. *Why:* such columns were analysed as metabolites without a warning (task 0001).

## 2026-12-01: how we work

- **Claude drafts, hermes runs.** Claude writes task files, patches, tests and docs outside myDRE, from code and
  synthetic data only. Inside myDRE a hermes agent applies a patch, runs the tests and the real data; a second
  hermes session (or Claude) checks the change against its task file. *Why:* Claude never sees real data, and an
  agent checking its own work misses things.
- **No agent per data source, no autonomous analysis agent.** One agent per task, plus a separate checker.
  Checks per modality (columns, ids, timepoints, zeros, units) are code, not agents. Statistical methods are fixed
  in code; interpreting results is the researcher's job. *Why:* the problems are at the seams between data
  sources, all modalities share the same core files, and every extra agent adds coordination errors.
- **Patient ids and measured values never leave myDRE.** Reports for Claude hold counts, labels, column names and
  descriptions of problems only; example ids in loading notes and error messages are removed first.
  *Why:* pseudonymised ids are still personal data.
- **The repository stays public.** So it holds no patient or sample ids, no measured values and no per-patient
  lists: not in code, comments, tests, docs or saved settings. Examples use made-up numbers. *Why:* anything in the
  repository is published.
- **Study overview in `docs/study_design.md`, at study level only.** A per-patient overview is generated from the
  metadata files inside myDRE when needed (to `output\<user>\`), never kept by hand. *Why:* a hand-kept list
  drifts from the metadata, and it is patient data.

## 2026-12-01: studies.toml and new datasets

- **The study and disease rules are in `studies.toml`** (timepoint overrides, id prefixes, the diseases of each
  study, disease labels and stages, score names, manual-loading folders), checked by `study_config.py`. A new
  study needs no code. Hermes may add a study or change values; the maintainer reads the diff. *Why:* new studies
  will be added to the drive.
- **New data is described in a dataset card** (`intake/<name>/card.toml`), drafted by `cards.py` and completed by
  hermes, who may create and update cards. Claude works from the card (analysis plan first, approved by the
  maintainer; then literature, loader, demo data, pages). *Why:* the data never leaves myDRE; the card can.
- **A group of a disease the study does not have is an artifact** (generalised from "MF on a 1806 row"): it
  becomes the patient's actual group.
- **The dashboard keeps reading the data where and as it is.** A FAIR (ISA-Tab) copy is made only for a NEW dataset,
  only on request, by a separate tool, under `output\`; nothing reads it back. *Why:* no extra copies of the data.
- **That tool is `fair_isa.py`, writing ISA-Tab 1.0** (investigation, study and assay files, the values long in one
  data file, provenance with SHA-256 of the sources). The mapping (`intake/<name>/isa.toml`) holds column names and
  labels only; ontology terms come from `vocabulary.toml`, where Claude adds a term only with a checked accession
  (others are written as plain text). Timepoints are named as the dashboard names them. It refuses an output folder
  in the repository or next to the source files, and checks every value against the source. *Why:* ISA-Tab is what
  MetaboLights and the ISA tools read, and fits several assays per study; a copy that differs from the source would
  be worse than none.

## 2026-12-01: what hermes found on the real data (tasks/0002 report)

- **Two visits near one timepoint stay apart**: new timepoint `follow-up2` after `follow-up`; 1806 energy `112` ->
  follow-up2, 1947 `62` -> mid2. *Why:* most patients have samples at both labels; mapping them to one visit averaged
  them. Keeping them apart loses nothing: on Data setup either label can still be mapped to the same visit.
- **Biotaviz exports: read counts and proportions.** The microbiome files exist twice for the same samples: taxon rows
  as read counts, and as proportions (with the root still holding the reads). The reader recognises a proportions
  tree (its first level sums to 1 or 100 per sample while the root is far larger) and reads it as proportions; both
  give the same profile. A sample in both files is one sample (no discrepancy) when the profiles agree within 0.005
  per taxon; the read-count file is used. *Why:* read as counts, the proportions file came out almost all
  "Unclassified"; read correctly, the choice of variant no longer changes the result.
- **A group label in the stage column is not a stage** (the row's own group, healthy, or a disease label that is not
  a stage of that disease); `mf` is no longer an MF stage. *Why:* an older 1947 metadata file writes the group in
  the stage column.

## 2026-12-01: new data comes in through the drive

- **The drive is the only way in.** New studies and modalities are added by putting their data and metadata files
  in a study folder on Z:, like the existing data; the dashboard reads them there. *Why:* one layout, no copies, and
  the same files hermes describes are the ones the dashboard loads.
- **`intake.py` finds what is new**: a study folder not in `studies.toml` (it loads already, with guessed timepoints
  and the disease from its group labels; the tool drafts its block), and files no modality recognises (the tool
  drafts a card per study and modality folder, never overwriting one). It only reads the drive and prints no file
  names, ids or values. Data setup says the same in a note.

## 2026-12-01: modalities in one place

- **Every modality is one file in `modalities/`** (`MODALITY = Modality(...)`): how a file is recognised, its parts,
  the name words that pair it with its metadata file, its loader, and its dataset(s) with their page. The drive scan,
  Data setup, the overview, the literature check, the navigation and the cards read this registry; the lists in
  discovery, overview, literature and app.py are gone. *Why:* new modalities will come; adding one should be one
  file (plus literature and demo data), not edits in eight places.
- **One order for everything** (microbiome, energy, ceramides): recognition, pages, overview. The overview showed
  ceramides before energy; it now follows the navigation. Nothing else changed: on the demo drive every dataset,
  status line, note and timepoint is the same before and after.
- **Concentration data has a shared page** (`View.page = ""`): a new concentration-type modality needs no page code.
- **Manual loading keeps the three existing modalities**; new modalities are loaded from the drive.

## 2026-12-01: literature and overview

- **Every single-modality page has a Literature tab**, fed by `literature/findings.csv` (one row per published
  directional finding) and `literature/references.csv`; `literature/overview.md` is the readable overview. *Why:* the
  scientific context belongs next to the data, per modality and disease.
- **The check against the loaded data is descriptive only** (direction of medians per person, of paired lesional /
  non-lesional differences, or of a rank correlation; ≈ below 60% of pairs, 10% of the median or a correlation of 0.1).
  *Why:* it orients, it does not test; the Statistical analysis tab tests.
- **A modality without findings for a loaded disease shows related diseases** (MF: psoriasis, AD, vitiligo;
  psoriasis: AD, vitiligo), marked "from ...".
- **No PDFs and no copied text in `literature/`**, findings are paraphrased. *Why:* the repository is public.
- **Data setup opens with an overview** of what is loaded: a card per study, patients per study / group / modality, and
  patients per combination of modalities (UpSet). The unit is study + patient number.

## 2026-12-01: demo data

- **The demo data drive is written from `demo_spec.toml`** by `make_demo_data.py --drive`. Hermes fills the values
  from the real drive (task 0002), Claude keeps the format, the generator and the tests. *Why:* the demo should
  look like the real data, and the repository is public.
- **The spec holds rounded summary values only** (counts rounded to 5, 2 decimals, 2 significant digits, names as
  labels, percentiles instead of minima / maxima), checked by `check_spec_file`. Differences between groups, sites
  and timepoints are invented in the generator. *Why:* no ids, no per-patient values and no research result may
  leave myDRE.
- **Drive mode: every data file's timepoint labels are proposed on their own** (`timepoint_map(...,
  one_metadata_file=False)`). Manual loading keeps one mapping for skin and gut, which share one metadata file.
  *Why:* every data file has its own metadata file; mixing their labels moved microbiome visits.
- **A lesion that is in two metadata files with the same score is one match.** *Why:* the microbiome and ceramide
  metadata of a study both list the patient's lesions.
- **Two lesions with equal local severity: L1 is the most severe** (lesion 1, L2 lesion 2), and without any local
  severity the lesion number decides too. The number comes from the lesion code (NGID `lesion_site` L1 / L2, codes
  X2 / LE2, a `lesion_number` column). Without a code the lesions keep sharing the rank. *Why:* maintainer's rule;
  equal whole-number scores are common, and they were averaged.

## 2026-12-08: healthy volunteers' skin without a lesion code

- **A healthy volunteer's skin sample whose lesion_site is not a known code is healthy skin** (1947 writes 'HS'; the
  swab label is read first when it has a known code). 'HS' is never read as healthy skin for a patient: it is also
  hidradenitis suppurativa. A patient's skin row without a lesion status is still left out, with a note. *Why:* the
  1947 healthy volunteers were dropped; a healthy volunteer has no lesion to place.

## 2026-12-08: overlap and added value of two modalities

- **Ridge, with the penalty chosen by cross-validation inside the training patients** (the smallest error, not the
  'one standard error' rule). *Why:* many features and few patients need shrinkage; the maintainer asked for no
  more than the data ask for. Lasso was not used: with correlated features it picks one of a group at random.
- **Every number is out-of-fold, folds of whole patients stratified by study;** outcome standardised and
  features centred within study (within the visit's pair for lesional against non-lesional). *Why:* in-sample
  residuals of a penalised model are too small, and study levels are batch or another severity score.
- **'Beyond' is cross-fitted:** the second block minus what the first predicts of it explains the first block's
  residual. *Why:* otherwise the second block can explain the first block's signal that shrinkage left behind.
- **The PCoA is computed from one block alone;** study, site and skin type are labels. The constrained view
  partials them out. *Why:* maintainer's question; they are not data of the block.

## 2026-12-07: batch effects and the public reference

- **Groups are compared within a study, never across.** Patients against healthy volunteers: the volunteers of the
  patients' own study only (literature check, cross-disease); before, a study without volunteers (2230) was
  compared with another study's volunteers (1947), which is batch. Such a study now takes part through lesional
  against non-lesional skin of the same patients. Responders, severity correlations: per study, combined
  (Stouffer, weighted by size; `batch.stratified_mwu`). Subtypes: the association with study is shown, and
  'Centre within study' clusters without it. *Why:* every study was sampled, stored and measured on its own.
- **ComBat for pictures only,** and only where every study (or cohort) holds every group. *Why:* with a group in one
  batch only, ComBat removes the group with the batch.
- **The sequencing run / plate (`batch` column) is read per sample** (matched by sample id) and checked for
  confounding with timepoint, group and site; nothing is corrected for it automatically.
- **Public data: only differences within a cohort are compared** (standardised effects, random-effects pool,
  percentiles of each cohort's own controls). Raw values of different cohorts are never compared. *Why:* every
  public cohort is its own batch (lab, primers, platform, bioinformatics, units).
- **The public reference is built outside myDRE** (`reference/build_reference.py`) and comes in through the Z:
  drive as `PUBLIC_REFERENCE`, like other new data. It holds public data only; the dashboard reads it where it is.

## 2026-11-30: code review

- **One metadata file per data file**, picked by sample-id overlap first, then file name. Only these files are
  combined, in memory. *Why:* every data file has its own metadata file.
- **No hidden metadata.** No reference table, mapping table or other file is looked for or read, and a data sample
  without a metadata row is reported, not filled in from elsewhere.
- **No metadata written to disk by the code.** An uploaded metadata file is deleted right after loading; the
  combined metadata stays in memory (downloadable).
- **BIOM input removed.** The microbiome is read from Biotaviz files (drive) or filtered Emu TSVs (manual).
- **A patient is study + number;** an id with two studies' numbers is read by the own study's number.
- **A person in 2230 and 1947 is one person** in tests that pool or compare studies: their samples are permuted
  together and exchanged only with persons of the same studies. Per study (the default) nothing changes.
- **The paired lesional vs non-lesional test uses lesional and non-lesional samples only.** Healthy controls had
  been counted as lesional there.
- **Study-specific rules stay hard-coded for now** (timepoint overrides, id prefixes, NGID prefixes) where the
  metadata does not hold the information. *Replaced 2026-12-01: they are in `studies.toml`.*
- **Integrated page:** a test whose colour variable comes from the tested space itself gets a warning.

## Earlier (rules in `AGENTS.md` and the README)

- All sample metadata (group, stage, severities ...) comes only from the metadata files, never from data files.
- Data is matched to metadata by sample id, else by patient, site, timepoint (and lesion number).
- Lesional, non-lesional and nostril skin are separate levels, never averaged.
- Each file's timepoint is read from its own column and mapped to the dashboard's timepoints on the Data setup page.
- Zero concentrations mean "not detected": left out, no imputation by default (optional).
- Global severity belongs to one timepoint and is never carried to another.
- Single-modality pages do not default to baseline: timepoints, sites and patients can all be compared.
- Where one lesion per patient is needed, the most severe is used, with an option to show both.
- Severity colours: blue (lowest) to red (highest); green only for healthy.
