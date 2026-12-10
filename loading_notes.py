"""Which loading notes are worth a look (maintainer: only tell when something went wrong).

Loading writes a note for every step: how many rows a metadata file has, how samples were matched, which rule was
applied. Most say that a step went as it should. Data setup and the modality pages show only the notes that need
a look (data left out, values that disagree, something not found, a rule that had to fix the metadata); the routine
ones are listed here and stay available under "All loading notes".

A note is routine only if it matches a pattern below (and, for counts like "35 of 35", only if nothing is missing).
Every other note is shown: a new or changed message is never hidden by accident.
The metadata is judged as the combination of all files of a study: one file lacking a value that another file has is
no problem, and a sample matched on patient, site and timepoint (instead of its sample id) is matched. What is shown
is what could not be matched or used.
"""
from __future__ import annotations

import re

def _all(m: re.Match) -> bool:
    """'N of M': routine only when nothing is missing."""
    return m.group("n") == m.group("of")


# (pattern, check): routine when the pattern matches and the check (if any) holds
ROUTINE = [
    # metadata files read and combined
    (r"^\[metadata\] .+: \d+ rows \(studies [^)]*\)$", None),
    (r"^\[metadata\] combined \d+ rows of \d+ file\(s\) into \d+ samples.*; no discrepancies$", None),
    (r"^\[metadata\] the combined metadata \(in memory\):", None),
    (r"person\(s\) are in more than one study \(e\.g\.", None),
    (r"patient id\(s\) of other metadata files linked to the clinical metadata by number", None),
    (r"sample id\(s\) are not a DS##NBD## id and the row has no sequencing_id", None),
    (r"row\(s\) hold a group label, not a stage, in the stage column: left empty there", None),
    (r"rows share a sample_id within a study .*those samples are matched on patient, site and timepoint", None),
    (r"row\(s\) have only another study's patient number in observation_unit_identifier", None),
    (r"row\(s\) had a group of a disease the study does not have .*set to the patient's actual group", None),
    (r"skin sample\(s\) of healthy volunteers read as healthy skin \(lesion_site", None),
    (r"row\(s\) not read as ceramides: .*come from the metadata file, by sample id\)$", None),
    (r"metadata file\(s\) with 'backup' in the name are not used: ", None),
    (r"skin row\(s\) of healthy volunteers without a lesion_status: read as healthy skin", None),
    # patients and samples matched as they should be
    (r"study \S+: (?P<n>\d+) of (?P<of>\d+) patients linked to the metadata file on", _all),
    (r"^\[[^\]]+\] matched to the metadata file: (?!.*not in metadata)", None),     # every sample matched
    (r"microbiome sample name\(s\) are not a metadata sample_id but are in the metadata column .+: matched on that "
     r"column", None),
    (r"file: (?P<n>\d+) of (?P<of>\d+) rows have a 'sample source' in the metadata", _all),
    (r"metadata sample\(s\) have no microbiome data in the loaded files", None),
    # rules of the study design, applied as designed
    (r"healthy volunteer\(s\) were sampled at one timepoint only: they are the reference at every timepoint", None),
    (r"patient\(s\) have more than one lesional sample at a timepoint; the most severe is read from", None),
    (r"patient\(s\) have more than one lesional sample at a timepoint and no severity value for them; the lesion "
     r"number", None),
    (r"patient\(s\) have more than one lesional sample at a timepoint \(lesion codes\); lesion 1 is matched", None),
    (r"severity derived from PASI \(", None),
    (r"patient\(s\) have more than one stage: every sample gets the stage of its own visit", None),
    (r"patient\(s\) have more than one severity across their samples .*each sample keeps its own stage", None),
    (r"stages per visit: \d+ patient\(s\) reach a higher stage", None),
    (r"blister samples per Site label: ", None),
    # the maintainer's rule for a known error in the metadata (docs/study_design.md: Severity)
    (r"have global severity 0 while the lesional rows of the same visit have a score: the 0 is ignored", None),
    # how a file was read
    (r"the taxon rows hold proportions \(a sample sums to [\d.]+\), not read counts: read as proportions", None),
    (r"sample\(s\) are in two files with the same profile", None),
    (r"metadata column\(s\) in this table are not used \(metadata comes from the metadata file only\)", None),
    (r"column\(s\) not used as features \(feature_filter\)", None),
    (r"row\(s\) of feature\(s\) not used as features \(feature_filter\)", None),
    (r"dropped \d+ .+\(s\) without any value above zero", None),
    (r"are left out of the analysis of that .+ unless imputation is switched on", None),
    # draft loaders (SKINERGY)
    (r"genes expressed \(CPM >= 1 in \d+% of samples\)", None),
    (r"NPX \(log2\) stored as 2\^NPX", None),
    (r"cells / spots in \d+ sample\(s\)", None),
    (r"m/z x region features; the \d+ most variable kept", None),
]
_COMPILED = [(re.compile(p), check) for p, check in ROUTINE]                 # searched anywhere in the note


def is_routine(note: str) -> bool:
    """True when the note only says that a step went as it should."""
    text = str(note).strip()
    for pattern, check in _COMPILED:
        m = pattern.search(text)
        if m and (check is None or check(m)):
            return True
    return False


def split(notes) -> tuple[list, list]:
    """(notes that need a look, routine notes), each in the original order."""
    notes = list(notes)
    return [n for n in notes if not is_routine(n)], [n for n in notes if is_routine(n)]
