# Study design (study level only)

The facts about the studies that the code relies on, for the people and agents who work on it: Claude, which writes
drafts outside myDRE, and the hermes agents inside myDRE. When a fact changes, change it here first, then in the
code. Lines marked **(to check)** are not confirmed yet.

**This repository is public.** This file holds study-level facts only: no patient or sample ids, no measured
values, no per-patient lists. Example ids use made-up numbers (9xx). A per-patient overview is generated from the
metadata files inside myDRE when it is needed (see `docs/decisions.md`), never written down here.

## Studies

| Study | Population | Skin sites | Gut | Energy metabolism | Ceramides | Timepoints |
|---|---|---|---|---|---|---|
| 2230 | MF of varying severity, incl. Sézary syndrome and folliculotropic MF | lesional (up to two lesions per patient), non-lesional, nostril | no | no | yes | baseline; follow-up optional, so mostly baseline |
| 1947 | mild MF + healthy controls | lesional, non-lesional (healthy: healthy skin); nostril only for the patients who are also in 2230 | yes | no | yes | baseline, mid, mid2 (skin `visit2.1`), follow-up; most modalities only baseline and follow-up |
| 1806 | psoriasis of varying severity (PASI) + healthy controls | lesional, non-lesional (healthy: healthy skin); no nostril | yes | blister fluid and plasma | yes | baseline and follow-up; energy metabolism also day 28 |

- Healthy controls have one sample per modality, at a single visit (label `0` or `nvt`). In the dashboard they are
  the healthy reference at every timepoint.
- Treatment: 2230 is observational (no study treatment; per the maintainer, December 2026), so no response is
  computed for its patients (`studies.toml`: `observational = true`). 1947 and 1806 are not marked observational, so
  the Response tab uses them **(to check)**. None of the current metadata files has a treatment column; the SKINERGY
  metadata will.
- Some patients are in both 2230 and 1947 (see "Patients and ids").

## Modalities

| Modality | Where (data drive) | Timepoint column | Level | Notes |
|---|---|---|---|---|
| Skin microbiome | Biotaviz file per study (manual mode: filtered Emu TSVs) | metadata `timepoint` | local (per site, per lesion) | sample columns = sequencing ids (`DS##NBD##`) |
| Gut microbiome | Biotaviz file (1806, 1947) | metadata `timepoint` | systemic | stool samples |
| Energy metabolism | two files, blister fluid and plasma (1806) | `Sampling_time` | blister: local (lesional / non-lesional); plasma: systemic | mass spectrometry of succinate, fumarate, malate, isocitrate; columns `LCAB_ID`, `Subj_ID`, `Sampling_time`; only the names in `energy_loader.METABOLITES` are features |
| Ceramides | real data: one row per ceramide, one column per sample (the demo: one long table; one column per ceramide also loads) | metadata `visit` (one column per sample); `timepoint_code` (long table) | local (skin, tape strips) | class + chain length from the name (`NS_C34`, `Cer[NS]`, `Cer(d18:1/24:0)` ...); the sample columns are matched to the metadata by sample id (sample identifier, else sample name); a `subject` row is not used |
| Metadata | one metadata file per data file | `timepoint` / `visit` | per sample | NGID sheets (`Sample - NGID`): `sample identifier`, `sample name`, `sequencing id`, `observation unit identifier`, `sample source`, `visit`, `lesion site`, `diagnosis`, global / local severity; the ceramide metadata also has clinical columns (TEWL, response, ratios) and a `subject` column |

- Zero concentrations mean "not detected": left out, not imputed by default (imputation is an option).
- Lesional, non-lesional and nostril skin are separate levels and are never averaged.

## Timepoints

The dashboard's timepoints are `screening`, `baseline`, `mid`, `mid2` (a second visit between mid and follow-up),
`follow-up` and `follow-up2` (a second visit after follow-up). A patient's two samples at mid and mid2, or at
follow-up and follow-up2, are kept apart, never averaged. Every file keeps its own labels; on
the Data setup page each label is assigned to one of these, and the choice is saved in `timepoint_map.csv`. Known
labels (from `timepoint_map.csv` and the `timepoints` of each study in `studies.toml`):

| Study | File | Labels |
|---|---|---|
| 1806 | skin and gut microbiome | `d1` baseline, `d112` follow-up |
| 1806 | energy metabolism | `0` baseline, `28` mid, `111` follow-up, `112` follow-up2, `nvt` healthy control (single sample) |
| 1806 | other codes | `-14` screening |
| 1947 | skin microbiome | `visit1` baseline, `visit2` mid, `visit2.1` mid2, `visit99` follow-up |
| 1947 | gut microbiome | `d1` mid, `d83` follow-up (the gut samples are taken at the mid and follow-up visits, not at baseline; maintainer, 2 December 2026) |
| 1947 | other codes | `2` baseline, `61` mid, `62` mid2, `99` follow-up |
| 2230 | skin microbiome | `visit1` baseline, `visit2` follow-up |
| 2230 | other codes | `1` baseline, `2` follow-up |

Two visits, not two names for one (tasks/0002 report; confirmed by the maintainer): in the 1806 energy file most
patients have a sample at both `111` and `112`, and in the 1947 ceramide file patients have samples at both `61` and
`62`. Mapped to one visit, a patient's two samples were averaged; they are now `follow-up` / `follow-up2` and `mid` /
`mid2`. In 1947, `61` is `visit2` (mid) and `62` is `visit2.1` (mid2) of the skin microbiome.

## Severity

- **Stage / severity group:** MF stage from the metadata `stage` column (a group label written there, e.g. `MF` in
  an older 1947 file, is not a stage: left empty, so the stage comes from the other file); psoriasis mild / moderate / severe from PASI
  (cut-offs 10 and 20). Healthy controls: `healthy`, severity 0.
- **A stage can change over the visits, but never get lower** (IA to IB is possible, IB to IA never; maintainer).
  Every sample has the stage of its own visit; a visit without a stage has that of the last earlier visit with one
  (before the first staged visit: the first stage). A visit with a lower stage than an earlier visit keeps the
  earlier one and is listed in the loading notes, to be checked in the metadata. The order is `stage_order` in
  `studies.toml` (IA < IB < IIA < IIB < III(A/B) < IVA(1/2) < IVB; subtypes like FMF are not ordered).
- **Scores:** psoriasis global = PASI, local = lesional severity (the local version of the PASI score); MF global =
  mSWAT, local = CAILS.
- **Global severity** (`global_severity`): one value per patient per timepoint, shared by every site and lesion at
  that timepoint and never carried to another timepoint. Non-lesional sites sometimes erroneously have global_severity = 0.
  Then global_severity of the lesional match at the same timepoint has to be used: whenever a non-lesional row (any
  site that is not lesional: non-lesional or nostril skin, blister, plasma, gut) has 0 and the lesional rows of that
  visit have a non-zero value, the 0 is wrong and ignored (maintainer), so that visit's value is used.
- **Local severity** (`local_severity`): per lesion, lesional samples only. In 2230 a patient can have a more and a
  less severe lesion; where one lesion per patient is needed, the most severe is used, with an option to show both.
- Colours: severity from blue (lowest) to red (highest) with a colour bar; green only for healthy.

## Patients and ids

- **A patient is study + number.** Numbers overlap between studies: number 27 in 2230 and number 27 in 1947 can be
  two different people. Numbers are never compared across studies.
- **Prefixes** (`id_prefixes` in `studies.toml`): 2230 = `2230` / `1393`; 1947 = `1947` / `1394`;
  1806 = `1806` / `CMD00304`. The observation unit identifier is `<study>_<patient number>`; for 1806 it starts with the CMD number (`CMD00304_<patient number>`), not the study number (maintainer, 10 December 2026). The dashboard reads the patient number after either prefix.
- **A person in 2230 and 1947** has a number in each, written as `1393_<2230 number>_1394_<1947 number>` (made-up
  example: `1393_901_1394_902`). Each study uses its own number; the two study patients are linked as one person,
  and tests that pool studies move that person's samples together.
- **Such a person took part in 2230 and 1947 on different occasions** (maintainer, 2 December 2026): every sample,
  visit and score belongs to one study and is never combined with the other study's. A metadata row's study is
  the CHDR folder of its metadata file. The global and local severities that disagreed within a visit (task 0003)
  came from rows of one study's occasions in the other study's metadata file; the maintainer is correcting those
  files.
- **Sample ids:** sequencing ids `DS##NBD##` (Biotaviz sample columns, NGID `sequencing_id`); NGID sample
  identifiers are `<prefix>_<DS id>` or a hex swab barcode; energy metabolism: `LCAB_ID`.
- **Energy `Subj_ID`** is `<number>_<letters>` and is matched on the number.

## Data drive layout

- Network drive (`Z:`), one folder per study: `CHDR<study number>`, each with a `metadata` folder and a `processed`
  folder with one subfolder per modality.
- Every data file has ONE matching metadata file, picked by sample-id overlap and file name (study number,
  skin / gut / blister / plasma, version V1 / V2). No other metadata is used.
- Manual mode (older layout): `meta_data_all/`, `energy_metabolism/`, `ceramides/` and `sequencing/` folders next to
  the dashboard; the sequencing folders per study are in `load_studies.STUDIES`.

## Where the rules are

- How data is matched and what is never done: `AGENTS.md` ("Data rules for loaders").
- Choices made and why: `docs/decisions.md`.
- Work in progress: `tasks/`.
