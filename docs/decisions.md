# Decisions

Choices made on purpose, newest first, each with the reason. Agents: do not undo or "fix" one of these; if a task
seems to need that, stop and ask the maintainer. To change a decision, add a new entry that replaces it, and say
so in the old one.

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
  metadata does not hold the information.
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
