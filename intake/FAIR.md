# FAIR copy of a new dataset (ISA-Tab), optional

The dashboard reads the data where and as it is; nothing is copied for it. Only for a **new** dataset, and only when
the maintainer asks, hermes can make a FAIR copy in **ISA-Tab** (investigation / study / assay files, the format of
MetaboLights and the ISA tools) with `fair_isa.py`. The copy is written to `output\<user>\isa\<name>\` next to the
repository folder, inside myDRE. The dashboard does not read it, and it is not committed.

## Steps (hermes, inside myDRE)

1. The dataset has a complete card, `intake\<name>\card.toml` (`intake/README.md`).
2. Copy `intake\example\isa.toml` to `intake\<name>\isa.toml` and fill it in from the card:
   - `[data]`: layout (`samples_x_features`, `features_x_samples` or `long`), the sample column (or the feature
     column), columns that are not measurements (`skip_columns`), decimal (`point` or `comma`), unit;
   - `[metadata]`: the columns for sample, subject, timepoint, site, group, stage and severity scores;
   - `[sites."<label>"]` for every site label: `organism_part` (a term in `vocabulary.toml`), `lesion_status` and
     `material` (plain words);
   - `[groups]`: every group label -> a disease in `vocabulary.toml`, or `healthy`;
   - `[assay]`: measurement and technology type (terms in `vocabulary.toml`), platform, how the samples were taken.
3. Check it: `hermes\python.cmd fair_isa.py --check intake\<name>\isa.toml` must report no problems. A term that is
   not in `vocabulary.toml` is reported: ask Claude to add it (Claude checks the accession in the ontology).
4. Make the copy:

   ```
   hermes\python.cmd fair_isa.py --mapping intake\<name>\isa.toml --study <study> ^
       --data <data file> [--data-sheet NAME] --metadata <metadata file> [--metadata-sheet NAME]
   ```

   It prints counts only: samples, samples matched to the metadata, group labels not in the mapping, features,
   values, cells that are not a number (kept as written in the `Note` column).

## What the copy holds

| File | Content |
|---|---|
| `i_investigation.txt` | the investigation, the study, its assay, the protocols, the ontologies used |
| `s_<study>.txt` | one row per sample: subject (source), organism, disease, stage, organism part, lesion status, material, severity, timepoint (factor; the study's own label as a comment) |
| `a_<study>_<name>.txt` | one row per sample: the assay and the data file |
| `data/<name>.tsv` | the values, long (sample, feature, value with a decimal point, note) |
| `PROVENANCE.tsv` | the source files with their SHA-256, the mapping and the vocabulary |
| `README.md` | the counts |

Timepoints are named as the dashboard names them: `studies.toml` when it covers every label, otherwise the proposal
of Data setup. The tool checks that every value of the copy equals the source before it finishes.

## Rules

- Only for a new dataset, only on request. Existing data is not converted.
- The raw files are only read. The copy is never written into the repository or next to the source files (the tool
  refuses both).
- The copy holds ids and values: it stays in myDRE. Report only the printed counts.
- `isa.toml` may be committed (column names and labels only); `--check` must pass first.
