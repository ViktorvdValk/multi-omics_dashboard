# modalities/: one file per modality

A modality is what a data file on the drive holds: the microbiome (Biotaviz trees), energy metabolites, ceramides;
and, as drafts for SKINERGY (`docs/skinergy.md`): transcriptomics, proteomics, metabolomics, lipidomics, MALDI-MSI
and spatial cell-type tables.
Each file here defines `MODALITY = Modality(...)`. The rest of the dashboard reads this registry (`modalities/__init__.py`):

| Who | Uses |
|---|---|
| drive scan (`discovery.py`) | `recognise` (first that recognises a sheet wins, in `order`), `part_of`, `locations`, `looks_for` |
| Data setup | the modality and part choices, `sample_ids` (to pick the metadata file), `load` (per modality, its own errors) |
| datasets.py | `View.ids_from_metadata` (ids are the metadata's own ids: patients linked directly, shared timepoint labels) |
| overview, literature | view keys, order, short names, chip colours, `View.default_site` |
| navigation (`app.py`) | one page per `View`, in order: `View.page`, or the shared page for concentration data; a `View(draft=True)` only when its dataset is loaded (`page_views`) |

Manual loading (one folder and fixed files) keeps the three existing modalities; a new modality is loaded from the drive.

## Adding a modality (Claude, from the dataset card and the approved analysis plan)

The files are on the drive already (that is how new data comes in); Data setup lists them as not recognised, and
hermes has drafted and completed their card with `intake.py --write` (intake/README.md).

1. **The loader**: a function that turns the chosen files into a `datasets.Dataset`. For a concentration-type table
   (a sample id, subject and timepoint column plus one column per feature, or long), `datasets.tidy_table` +
   `datasets.abundance_dataset` do most of it (see `energy_loader.py`). Put a larger loader in its own
   `<name>_loader.py`.
2. **`modalities/<name>.py`**:
   ```python
   MODALITY = Modality(
       name="cytokines", label="Cytokines", order=40,
       recognise=recognise,            # head (first rows, text, no header) -> why, or ''
       looks_for="cytokine columns",
       parts=("-",), part_of=None,     # several parts (e.g. blister / plasma): give part_of(file and folder name)
       locations=(),                   # (location, regex) of file names, to pair data and metadata files by name
       load=load,                      # (items, ctx) -> Loaded(datasets, status, notes, flags)
       views=(View("cytokines", "Plasma cytokines", "Cytokines", colour="red"),),
   )
   ```
   `recognise` must not claim files of another modality: make it specific (several named columns, not one).
3. **The page**: nothing to do for concentration data (`View.page = ""` gives the shared page: overview, profile,
   features, ordination, statistics, literature). A page of its own, or an extra tab, goes in `views/` and is named
   in `View.page = "views.<file>:<function>"`.
4. **Literature**: rows in `literature/findings.csv` with the view key as modality; a section in
   `literature/overview.md`.
5. **Demo data**: a section in `demo_spec.toml` and a generator in `make_demo_data.py`, so the tests and the demo
   drive have it.
6. **Tests**: `python -m pytest tests` (`tests/test_modalities.py` checks the registry: `modalities.check()`).
   `tests/test_modalities.py` also shows a complete made-up modality in one file.

Order: `order` decides the recognition order and the order of the pages and the overview (microbiome 10,
metabolomics 15, energy 20, lipidomics 25, ceramides 30, transcriptomics 40, proteomics 45, MALDI 50, spatial 55).
A wide rule must come after the narrow ones it would otherwise claim: plasma metabolomics (15, at least 20 compounds)
before energy (5 named TCA metabolites); lipidomics (25, several lipid classes) before ceramides (Cer only).

## Drafts

A modality written before its data exists (SKINERGY) has `draft=True` on its views: the page is hidden until such data
is loaded, and Data setup says the loader is a draft. When the first real file arrives: compare it with the format in
the header of `omics_loaders.py`, change the recogniser and matrix function where needed, add a test with a made-up
file of the real layout, and set `draft=False`.
