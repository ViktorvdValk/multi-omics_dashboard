# 0006: Where the global severity comes from

- **Status:** open
- **Owner:** Claude (code, patch 0040), hermes (apply, run the tests and the real data, report)
- **Patch:** 0040 (after the commit `FIX:Severity_issue`)

## Why

The maintainer: the global severity seems to be read not from the metadata files in the `metadata/` folders that
Data setup proposes, but from another file. Several metadata files are combined per study (one per data file,
task 0005), and a corrected file saved under a new name next to the old one was a tie on name: the old file won.

## What Claude did (patch 0040)

- Data setup > "Check every sample against the metadata file": a column "used comes from" names the metadata
  file(s) each used local and global severity was read from (this sample's own row, or the rows of its visit).
- Data setup > "Metadata files": a column "other files with its ids".
- Of the files holding about as many of a data file's ids (90%), the most recently modified is used, then the most
  similar name. When more than one file holds a loaded data file's ids, a note under "To check after loading" says
  which is used and which are not, and whether another one is combined anyway.
- The note on visits with different global severity values names the files of the disagreeing rows.
- Tests: `tests/test_metadata_source.py` (synthetic: a corrected copy next to the old file).

## Done when

- [ ] All tests pass: `hermes\python.cmd -m pytest tests`.
- [ ] Load all (drive mode). Per study: the names of all files in the `metadata/` folders (subfolders too), and from
      Data setup > "Metadata files" every row (data file, loaded, metadata file, sample ids found, other files
      with its ids). File names only.
- [ ] The "To check" notes about several metadata files holding a data file's ids, as they are written (they hold
      file names, no ids).
- [ ] Check every sample > global_severity: per dataset, the number of samples by "used comes from" (the text
      before the colon and the file name after it). Is any file used that the maintainer would not expect (an
      older copy, another study's file, a file outside its study's `metadata/` folder)?
- [ ] The same counts before this patch are not available; instead, say whether the values the maintainer
      flagged now come from the file he expects.

## Do not

- Change, move or delete any metadata file: report what is there.
- Put ids, values or per-patient lines in the report: counts per study, dataset and file name only.

## Report back

The lists and counts above, and anything that looks wrong.
