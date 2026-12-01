# intake/: dataset cards for new data

## How new data comes in: the drive

New data comes in **only through the data drive (Z:)**, as the existing data did: its data file(s) and metadata
file(s) are put in a study folder,

```
Z:\CHDR<study>_<anything>\
    metadata\                    the metadata file(s)
    processed\<modality>\        the data file(s)
```

a new folder for a new study, the existing folder for new data of an existing study. The dashboard reads them where
they are (nothing is copied). Then:

| What is new | What happens |
|---|---|
| a new version of a file of a known modality | nothing to do: Data setup lists it and pairs it with its metadata file |
| a new study, known modality | it loads already; Data setup says the study is not in `studies.toml`. Hermes adds it (block drafted by `intake.py`) |
| a new modality (files no modality recognises) | Data setup says they are not recognised. Hermes drafts a card (`intake.py --write`), completes it; Claude adds the modality from the card |

```
hermes\python.cmd intake.py --drive Z:\            what is new (nothing written)
hermes\python.cmd intake.py --drive Z:\ --write    + card drafts in intake\<study>-<modality folder>\card.toml
```

`intake.py` only reads the drive. It prints a `studies.toml` block for every new study (diseases from its group
labels, the timepoint labels as the dashboard guesses them) and drafts a card per study and modality folder of
unrecognised files, with the metadata file that holds their sample ids. An existing card is never overwritten. What
it prints names studies, folders and counts only, so it can go into the task report.

## Dataset cards

A **dataset card**, `intake/<name>/card.toml`, describes a new modality (or a changed file layout) without holding
any of its data. The card leaves myDRE; the data does not. From the card, Claude writes the analysis plan, the
literature, the loader, the demo data and the pages (task template: `tasks/TEMPLATE.new-dataset.md`).

### Making a card by hand (hermes, inside myDRE)

`intake.py --write` drafts the cards of unrecognised files. For a file it does not draft (e.g. a known modality
whose layout changed), draft one yourself:

```
hermes\python.cmd cards.py draft <data file> [--sheet NAME] <metadata file> --role metadata  > intake\<name>\card.toml
```

`draft` reads the files and fills in what it can: file format and layout, the columns and their probable role,
labels of timepoint / site / group columns, rounded counts, shares of missing and zero values, the order of
magnitude of the values. It never writes an id or a measured value: columns named like ids (e.g. one column per
sample) are only counted, with their shape (`DS00NBD251` -> `AA##AAA###`); values of id columns are never listed.

Then complete the card by hand:

- `[dataset]`: `name`, `modality` (existing or new), `kind` (shares, concentrations, counts, measurements, scores,
  images), `sample_type`, a `description` in words; set `status = "complete"`.
- Check every guessed column `role` (sample_id, subject, timepoint, site, group, score, feature, value,
  measurement, sample, metadata, other).
- `[quirks] notes`: what is unusual, in words (e.g. "two header rows", "healthy volunteers have no site label").
- A new study: add it to `studies.toml` as well.

```
hermes\python.cmd cards.py check intake\<name>\card.toml
```

`check` must report no problems before the card is committed. It names the place of a problem, never the value.
Hermes may create a card and update it when the data changes; the maintainer reads the diff before it is committed.

## Rules

- A card describes; it never copies. No ids (also not as examples), no dates, no file names (the folder below the
  study folder is fine), no measured values: counts are rounded to 5, shares to 2 decimals, values only as an order
  of magnitude.
- Labels are listed only for timepoint, site and group columns, and only when they are plain names or short codes.
- One card per dataset (data file + its metadata file); several files of one dataset go in one card.

`example/card.toml` is a complete card, made from the synthetic demo drive.

## Optional: a FAIR copy

Only for a new dataset, and only when the maintainer asks: `fair_isa.py` makes an ISA-Tab copy under `output\`
(see `FAIR.md`; example mapping: `example/isa.toml`). The dashboard does not use it.
