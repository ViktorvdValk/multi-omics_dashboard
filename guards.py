"""
guards.py -- checks for files that may leave myDRE (demo_spec.toml, studies.toml, dataset cards).

The repository is public. A file that hermes writes inside myDRE and that is then committed must not hold anything
shaped like an id, a date, a file name or a path. text_problems() searches the whole text, comments included, and
names the place of a problem (line, column), never the value: the value may be the very thing that must not be
shown.
"""
from __future__ import annotations

import re

# the shapes of ids, dates, file names and paths
ID_IN_TEXT = [
    re.compile(r"DS\d+NBD", re.I),                                              # sequencing ids
    re.compile(r"(?<![\w])(?:1393|1394)_\w|CMD\d{3,}|TES\d{3,}", re.I),         # NGID / LCAB ids
    re.compile(r"(?<![\w.])\d{1,4}_[A-Za-z]{2}(?![\w])"),                        # subject id with initials
    re.compile(r"(?<![\w])(?=[0-9A-F]*\d)(?=[0-9A-F]*[A-F])[0-9A-F]{8,}(?![\w])", re.I),   # hex swab barcodes
    re.compile(r"(?<![\w.])\d{1,2}[-/.]\d{1,2}[-/.]\d{2,4}(?![\w])|(?<!\d)(?:19|20)\d{2}-\d{2}-\d{2}"),   # dates
    re.compile(r"(?<!\d)(?:19|20)\d{2}(?:0[1-9]|1[0-2])(?:0[1-9]|[12]\d|3[01])(?!\d)"),   # dates as YYYYMMDD
    re.compile(r"\w\.(?:xlsx?|csv|tsv|txt|biom)(?![\w])", re.I),                 # file names
    re.compile(r"[A-Za-z]:\\|\\\\|/mnt/|/home/|/Users/|myDRE[\\/]", re.I),       # paths
]
# a plain label: a name (letters first) or a short number such as a visit code
LABEL_OK = re.compile(r"^(?:[A-Za-z][A-Za-z0-9 .+\-]{0,29}|-?\d{1,3}(?:\.\d)?)$")
ID_LIKE = re.compile(r"\d{4,}|_|DS\d+NBD|[\\/:]|\.(?:xlsx?|csv|tsv|txt)$", re.I)


def text_problems(text: str, allow=()) -> list:
    """Every place in `text` shaped like an id, a date, a file name or a path. `allow`: exact strings that may
    appear (e.g. the study id prefixes in studies.toml); they are blanked before the search."""
    problems = []
    for n, line in enumerate(text.splitlines(), 1):
        for a in sorted((a for a in allow if a), key=len, reverse=True):
            line = re.sub(r"(?<![\w])" + re.escape(a) + r"(?![\w])", " " * len(a), line)
        problems += [f"line {n}, column {m.start() + 1}: looks like an id, a date, a file name or a path"
                     for rx in ID_IN_TEXT for m in rx.finditer(line)]
    return problems


def label_problem(v) -> str:
    """'' for a plain label (a name, or a short number such as a visit code), else what is wrong with it."""
    if not isinstance(v, str):
        return "is not text"
    if ID_LIKE.search(v) or not LABEL_OK.match(v):
        return "is not a plain name (no '_', no run of 4 digits, no file name or path)"
    return ""
