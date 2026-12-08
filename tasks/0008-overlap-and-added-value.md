# 0008: Overlap and added value of ceramides and the skin microbiome

- **Status:** open
- **Owner:** Claude (code, patch 0044), hermes (apply, run the tests and the real data, report)
- **Patch:** 0044 (after 0040-0043)

## Why

The maintainer: can the microbiome explain what the ceramides leave unexplained, and how much information do the
two share? For every outcome: local severity, global severity, lesional against non-lesional skin, response.

## What Claude did

- `added_value.py`: samples of two modalities matched on patient, visit, site and lesion; per outcome ridge
  regression (penalty chosen by cross-validation inside the training patients), out-of-fold R² of each block, both
  together, the shared and unique parts, the second block beyond the first (cross-fitted), permutation p values
  (whole patients within study; for lesional against non-lesional the labels of a visit swapped); the overlap of
  the two blocks without an outcome; the residual on the second block's PCoA and in a partial redundancy analysis.
- Page **Overlap & added value** (Across modalities). Default blocks: ceramides first, skin microbiome second.
- Tests: `tests/test_added_value.py` (synthetic blocks with and without added value).

## Done when

- [ ] All tests pass: `hermes\python.cmd -m pytest tests`.
- [ ] Load all (drive mode). Page **Overlap & added value**, ceramides first, skin microbiome second, ceramides as
      species, default settings, Run. Did it run without an error, and how long did it take (minutes)?
- [ ] The ⚠ notes as written (they name outcomes and studies, no ids).
- [ ] Per outcome: the number of patients and samples, the studies, and the number of features of each block (the
      table's columns 'patients', 'samples', 'studies', 'features ...'). Do not report R², AUC or p values.
- [ ] The same with ceramides as classes: did it run?
- [ ] Each outcome in detail, both orders, every tab: did each render without an error?
- [ ] Anything that looks wrong, in words.

## Do not

- Put ids, values, R², AUC, p values or coefficients in the report: counts, names of outcomes and studies, yes / no.

## Report back

The counts above, the notes, and anything that looks wrong.
