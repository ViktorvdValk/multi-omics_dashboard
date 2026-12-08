"""Load filtered Emu tables for studies 2230, 1947, and 1806 (skin, nostril and gut samples)."""
from __future__ import annotations

import argparse
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

import datasets as DS
import skin_engine as E
import study_config as SC


DATA_ROOT = Path(os.environ.get("MULTIOMICS_DATA_ROOT", ""))
FILTERED_SUFFIX = "_rel-abundance_filtered.tsv"

# Manual loading: every study maps to a LIST of Emu output folders (studies.toml: manual.emu_folders). The faecal
# (FC) samples of 1947 are assumed to sit in the shared 1806 folder; a metadata sample without a matching TSV is
# reported in the notes, so a wrong assumption shows up immediately. Add folders in studies.toml.
STUDIES = {s: [Path(f) for f in folders] for s, folders in SC.manual_emu_folders().items()}

# Order of ALL severity labels from mildest (blue) to most severe (red), lower-case, as they appear after
# loading (MF stages from the 'stage' column, psoriasis mild/moderate/severe derived from PASI). 'healthy' is
# always green and first. Labels you leave out are appended alphabetically. Example (adapt to your labels):
#   SEVERITY_ORDER = ["ia", "ib", "iia", "iib", "iiia", "iva", "ivb", "sezary", "mild", "moderate", "severe"]
SEVERITY_ORDER: list[str] = []
E.SEVERITY_ORDER = SEVERITY_ORDER

# A patient can have more than one lesion sampled at a timepoint (study 2230). Which one is the most severe is
# read from the 'local_severity' column of the metadata (LESION_COLUMN). If that column is absent, one of
# LESION_COLUMN_NAMES is used, and otherwise
# for a suffix in lesion_status ('lesional_1', 'lesional severe', 'lesional_tumor' ...).
# LESION_ORDER: values of that column from MOST to LEAST severe, e.g. ["tumor", "plaque", "patch"].
# Left empty, known words are used (tumor > plaque > patch, severe > moderate > mild, most > less severe);
# numbers count as a severity score (higher = more severe) in a *severity / *score / *grade column and as a
# lesion number (1 = most severe) otherwise. The rule that was used is reported in the loading notes.
LESION_COLUMN: str | None = "local_severity"
LESION_ORDER: list[str] = []
LESION_COLUMN_NAMES = ("local_severity", "lesion_severity", "lesion_score", "lesion_grade", "lesion_rank", "lesion_order",
                       "lesion_type", "lesion_nr", "lesion_number", "lesion_id", "lesion")
_LESION_WORDS = {"most severe": 3, "most_severe": 3, "severe": 3, "worst": 3, "primary": 3, "main": 3, "index": 3,
                 "tumor": 3, "tumour": 3, "moderate": 2, "plaque": 2, "less severe": 1, "less_severe": 1,
                 "least severe": 1, "mild": 1, "secondary": 1, "other": 1, "patch": 1}


def _lesion_scores(values: pd.Series, column: str) -> tuple[pd.Series, str]:
    """Severity score per value (higher = more severe) and a description of the rule used."""
    text = values.astype(object).map(lambda v: np.nan if pd.isna(v) or str(v).strip() == "" else str(v).strip().lower())
    if LESION_ORDER:
        order = [str(v).strip().lower() for v in LESION_ORDER]
        return text.map(lambda v: len(order) - order.index(v) if v in order else np.nan), f"LESION_ORDER {order}"
    numbers = pd.to_numeric(text.map(lambda v: v.replace(",", ".") if isinstance(v, str) else v), errors="coerce")
    if text.notna().any() and numbers[text.notna()].notna().all():                 # decimal comma or point
        if re.search(r"sever|score|grade", column):
            return numbers, f"'{column}': higher number = more severe"
        return -numbers, f"'{column}': lesion 1 = most severe"
    known = text.map(lambda v: _LESION_WORDS.get(v, np.nan))
    unknown = sorted(set(text.dropna()) - set(_LESION_WORDS))
    rule = f"'{column}': " + " > ".join(sorted(set(text.dropna()) & set(_LESION_WORDS), key=lambda v: -_LESION_WORDS[v]))
    if unknown:
        rule += f" (values not understood: {unknown[:5]}; set LESION_ORDER in load_studies.py)"
    return known, rule


def local_severity_values(rows: pd.DataFrame, site: pd.Series) -> pd.Series:
    """The LESION_COLUMN value of every lesional sample as a number (decimal comma allowed). For a local
    severity score higher = more severe. A handful of unparseable values are left as NaN instead of
    discarding the whole column. NaN for other sites."""
    column = LESION_COLUMN.lower() if LESION_COLUMN else None
    if not column or column not in rows:
        return pd.Series(np.nan, index=rows.index)
    raw = rows[column].astype(object).map(lambda v: np.nan if pd.isna(v) or str(v).strip() in ("", "nan", "none", "<na>")
                                         else str(v).strip().replace(",", "."))
    values = pd.to_numeric(raw, errors="coerce")
    # score only the genuinely-word values (e.g. 'severe'); keep the numeric ones as-is
    words = raw.notna() & values.isna()
    if words.any():
        scored, _ = _lesion_scores(raw.where(words), column)
        values = values.fillna(scored)
    return values.where(site.eq("lesional").values)


# a lesion code with its number: L1 / L2, X2, LE2, lesional_2, lesion 2 ...
_LESION_CODE = r"^(?:lesional|lesion|les|le|l|x)[\s_\-:]*(\d+)$"


def lesion_numbers(rows: pd.DataFrame, codes: pd.Series | None = None) -> pd.Series:
    """Lesion number per row (1, 2 ...; NaN where there is none): a 'lesion_number' / 'lesion_nr' column, else the
    number in a lesion code (`codes`: the lesion status or site as written, e.g. L1 / L2, X2, LE2, lesional_2)."""
    for c in ("lesion_number", "lesion_nr"):
        if c in rows:
            n = pd.to_numeric(rows[c].astype(str).str.extract(r"(\d+)", expand=False), errors="coerce")
            if n.notna().any():
                return n
    if codes is None:
        return pd.Series(np.nan, index=rows.index)
    text = pd.Series(codes, index=rows.index).astype(object).map(
        lambda v: "" if v is None or (not isinstance(v, str) and pd.isna(v)) else str(v).strip().lower())
    return pd.to_numeric(text.str.extract(_LESION_CODE, expand=False), errors="coerce")


def severity_rank(score: pd.Series, number: pd.Series) -> pd.Series:
    """Rank of the lesions of ONE patient at ONE timepoint: 1 = highest score (higher = more severe); a lesion
    without a score counts as most severe. Equal scores (or none): the lesion with the lower lesion number is the
    more severe one (L1 before L2); without lesion numbers they share the rank."""
    s = pd.to_numeric(score, errors="coerce")
    n = pd.to_numeric(pd.Series(number, index=s.index), errors="coerce")
    out = pd.Series(1.0, index=s.index)
    for i in s.index:
        base = 1 + int((s > s[i]).sum()) if pd.notna(s[i]) else 1
        same = (s == s[i]) if pd.notna(s[i]) else s.isna()
        ahead = same & n.lt(n[i]) if pd.notna(n[i]) else pd.Series(False, index=s.index)
        out[i] = base + int(ahead.sum())
    return out


def rank_lesions(rows: pd.DataFrame, subjects: pd.Series, site: pd.Series, study: str):
    """lesion_rank (1 = most severe of the patient's lesions at that timepoint) and a label per sample.
    Equal scores: the lesion with the lower lesion number (L1) is the most severe (see severity_rank).
    Returns (site with suffixes removed, rank, label, notes)."""
    notes = []
    number = lesion_numbers(rows, site)
    site = site.copy()
    scores = pd.Series(np.nan, index=rows.index)
    rule = None
    column = LESION_COLUMN.lower() if LESION_COLUMN and LESION_COLUMN.lower() in rows else None
    column = column or next((c for c in LESION_COLUMN_NAMES if c in rows), None)
    if column and column in rows:
        scores, rule = _lesion_scores(rows[column], column)
    suffix = site.str.extract(r"^(?:lesional|lesion|l)[\s_\-:]+(.+)$", expand=False)
    has_suffix = suffix.notna() & ~site.str.startswith("non")
    if has_suffix.any():
        site = site.mask(has_suffix, "lesional")
        if rule is None:
            scores, rule = _lesion_scores(suffix.where(has_suffix), "lesion_status suffix")
    tp = (rows["timepoint"] if "timepoint" in rows else pd.Series("", index=rows.index)).astype(object).fillna("")
    lesional = site.eq("lesional")
    # object arrays: pandas 3 reads a list of two string arrays on a two-row Series as ONE key and fails
    key = [subjects.astype(str).to_numpy(dtype=object), tp.astype(str).to_numpy(dtype=object)]
    count = lesional.astype(int).groupby(key).transform("sum")
    multi = lesional & (count > 1)
    rank = pd.Series(np.nan, index=rows.index)
    rank[lesional] = 1.0
    label = pd.Series("", index=rows.index, dtype=object)
    if multi.any():
        sc = scores.where(multi)
        unranked = multi & sc.isna()
        by_number = (rule is None or unranked.all()) and number[multi].notna().all()
        if by_number:                              # no severity value at all, but lesion numbers (L1 / L2)
            sc = pd.Series(np.nan, index=rows.index)
        groups = sc[multi].groupby([subjects[multi].astype(str).to_numpy(dtype=object),
                                    tp[multi].astype(str).to_numpy(dtype=object)]).groups
        ties = 0
        for idx in groups.values():
            rank[idx] = severity_rank(sc[idx], number[idx])
            plain = sc[idx].rank(ascending=False, method="min").fillna(1)
            ties += int((rank[idx] != plain).any())
        label[multi] = np.where(rank[multi] == 1, "most severe lesion", "less severe lesion")
        n_pat = subjects[multi].nunique()
        if by_number:
            notes.append(f"[{study}] {n_pat} patient(s) have more than one lesional sample at a timepoint and no "
                         f"severity value for them; the lesion number (L1 / L2) says which is the most severe")
        elif rule is None or unranked.all():
            notes.append(f"[{study}] {n_pat} patient(s) have more than one lesional sample at a timepoint, but the "
                         f"metadata has no column saying which lesion is the most severe; their lesions are averaged. "
                         f"Set LESION_COLUMN (and LESION_ORDER) in load_studies.py.")
            rank[multi], label[multi] = 1.0, "lesion (severity unknown)"
        else:
            notes.append(f"[{study}] {n_pat} patient(s) have more than one lesional sample at a timepoint; the most "
                         f"severe is read from {rule}"
                         + (f". {int(unranked.sum())} lesion(s) without a value count as most severe"
                            if unranked.any() else "")
                         + (f". {ties} visit(s) have lesions with equal values: the lower lesion number (L1) "
                            f"counts as the most severe" if ties else ""))
    return site, rank, label, notes


# Values of the metadata 'site' column that are analysed ('skin' rows are split further by
# 'lesion_status' into lesional / non-lesional / nostril; 'gut' rows become site 'gut').
COMPARTMENTS = {"skin", "gut"}
# faeces / stool / gut at the start of a word (also after '_' or a digit, as in file names 'CHDR1806_FC'); a
# plain 'fec' would also match 'affected' or 'infection'. Use on lower-case text.
GUT_PATTERN = r"(?<![a-z])(?:gut|faec|fec(?:es|al)(?![a-z])|stool|fc(?![a-z]))"


def find_metadata(data_root: Path, metadata_path: str | Path | None) -> Path:
    if metadata_path:
        path = Path(metadata_path)
        return path if path.is_absolute() else data_root / path

    for filename in ("meta_data_all_complete.csv", "meta_data_all3_new.csv", "metadata_all3_new.csv"):
        path = data_root / filename
        if path.is_file():
            return path

    raise FileNotFoundError(
        "Could not find meta_data_all_complete.csv, meta_data_all3_new.csv or metadata_all3_new.csv "
        f"under {data_root}"
    )


def load_filtered_rank(
    results_dirs: list[Path],
    rank: str,
    allowed_samples: set[str],
    known_samples: set[str] | None = None,
) -> tuple[pd.DataFrame, int]:
    """Samples x taxa relative abundance from the filtered Emu TSVs in one or more folders.

    `allowed_samples` are the samples to load; `known_samples` (any study/site in the metadata) are
    ignored silently when found, so shared folders do not produce noise. Returns (matrix, n_unknown)."""
    known_samples = known_samples or set()
    files: list[Path] = []
    for results_dir in results_dirs:
        if not results_dir.is_dir():
            raise FileNotFoundError(f"Results directory does not exist: {results_dir}")
        found = sorted(results_dir.rglob(f"*{FILTERED_SUFFIX}"))
        if not found:
            raise FileNotFoundError(
                f"No *{FILTERED_SUFFIX} files found under {results_dir}"
            )
        files.extend(found)

    columns: dict[str, pd.Series] = {}
    origin: dict[str, Path] = {}
    ignored = 0

    for path in files:
        sample = path.name[: -len(FILTERED_SUFFIX)]
        if sample not in allowed_samples:
            if sample not in known_samples:
                ignored += 1
            continue
        if sample in columns:
            raise ValueError(
                f"Multiple filtered TSV files found for {sample!r}: {origin[sample]} and {path}"
            )

        df = pd.read_csv(path, sep="\t")
        required = {"tax_id", "abundance", rank}
        missing = required - set(df.columns)
        if missing:
            raise ValueError(
                f"{path} is missing required column(s): "
                f"{', '.join(sorted(missing))}"
            )

        if "keep_for_analysis" in df.columns:
            keep = df["keep_for_analysis"].astype(str).str.strip().str.lower()
            df = df[keep.isin({"true", "1", "yes", "y"})]

        df = df[
            df["tax_id"].astype(str).str.strip().str.lower() != "unassigned"
        ].copy()
        df["abundance"] = pd.to_numeric(df["abundance"], errors="raise")

        abundance = df["abundance"].to_numpy(dtype=float)
        if not np.isfinite(abundance).all() or (abundance < 0).any():
            raise ValueError(f"{path} contains invalid or negative abundance values")

        taxa = df[rank].fillna("Unclassified").astype(str)
        by_taxon = df.groupby(taxa)["abundance"].sum()
        if by_taxon.sum() <= 0:
            raise ValueError(
                f"{path} has no positive abundance after filtering"
            )
        columns[sample] = by_taxon
        origin[sample] = path

    if not columns:
        raise FileNotFoundError(
            "No filtered TSV sample IDs matched the metadata in "
            f"{', '.join(str(d) for d in results_dirs)}"
        )

    mat = pd.DataFrame(columns).fillna(0.0).T
    mat.index.name = "sample"
    return mat.div(mat.sum(axis=1), axis=0), ignored


# Position of a rank in a taxonomy (used for the Biotaviz levels)
_RANK_POSITION = {"superkingdom": 0, "kingdom": 0, "domain": 0, "phylum": 1, "class": 2, "order": 3,
                  "family": 4, "genus": 5, "species": 6}


# --------------------------------------------------------------- Biotaviz tables (V2: files on the data drive)
# A Biotaviz export is a tree: one row per taxon at every level, numbered 1. / 1.1. / 1.1.1. ..., the name written
# as "<rank> - <name>" ("no - Root", "phylum - Bacillota", "genus - Cutibacterium"), one column per sample with read
# counts. A higher level is the SUM of the levels below it, so only the rows of the chosen rank are used; the reads
# of the root that are not assigned down to that rank become "Unclassified" (as for the Emu tables).
_BIOTAVIZ_NAME = re.compile(r"^\s*([A-Za-z_ ]+?)\s+-\s+(.*\S)\s*$")
_BIOTAVIZ_ID = re.compile(r"^\s*\d+(\.\d+)*\.?\s*$")


def looks_like_biotaviz(frame: pd.DataFrame) -> bool:
    """frame: the first rows of a table read without header."""
    if frame.shape[1] < 3:
        return False
    first = frame.iloc[:, 0].astype(str).str.strip().str.lower()
    if first.str.startswith("#class").any():
        return True
    ids = frame.iloc[:, 0].astype(str).str.match(_BIOTAVIZ_ID)
    names = frame.iloc[:, 1].astype(str).str.match(_BIOTAVIZ_NAME)
    return int((ids & names).sum()) >= 3


SAME_PROFILE = 0.005      # two reads of one sample agree when no taxon differs by more than this share


def _biotaviz_parts(raw: pd.DataFrame, label: str = "") -> tuple:
    """(values: rows x samples, depth, level, name, notes) of a Biotaviz sheet read without header (all text)."""
    notes = []
    first = raw.iloc[:, 0].astype(str).str.strip()
    head = first.str.lower().str.startswith("#class")
    if head.any():
        h = int(np.flatnonzero(head.values)[0])
    else:                                              # no header row: the row before the first numbered row
        h = max(int(np.flatnonzero(first.str.match(_BIOTAVIZ_ID).values)[0]) - 1, 0)
    # an empty header cell is missing (NaN) when read from Excel with pandas 3, "nan" with pandas 2
    header = ["" if pd.isna(c) else str(c).strip() for c in raw.iloc[h]]
    body = raw.iloc[h + 1:].reset_index(drop=True)
    body = body[body.iloc[:, 0].astype(str).str.match(_BIOTAVIZ_ID) & body.iloc[:, 1].notna()]
    # keep every sample name together with its own column position: an empty header cell between samples
    # (a spacer or note column) must not shift the read counts onto the wrong sample
    named = [(j, c) for j, c in enumerate(header) if j >= 2 and c and c.lower() not in ("nan", "none")]
    cols, samples = [j for j, _ in named], [c for _, c in named]
    parsed = body.iloc[:, 1].astype(str).str.extract(_BIOTAVIZ_NAME)
    level, name = parsed[0].str.strip().str.lower(), parsed[1].str.strip()
    values = body.iloc[:, cols].apply(lambda c: pd.to_numeric(c.astype(str).str.replace(",", ".", regex=False),
                                                              errors="coerce")).fillna(0.0)
    values.columns = samples
    twice = pd.Index(samples).duplicated()
    if twice.any():                                   # same sample twice: the first column is used (also for the root)
        notes.append(f"{label}: sample column(s) appear twice, the first is used: {list(pd.Index(samples)[twice][:8])}")
        values = values.loc[:, ~twice]
    depth = body.iloc[:, 0].astype(str).str.strip().str.rstrip(".").str.count(r"\.")
    return values, depth, level, name, notes


def _proportion_scale(values: pd.DataFrame, depth: pd.Series) -> float | None:
    """1 or 100 when the taxon rows hold proportions while the root row holds the read count (the 'relative'
    companion export of a Biotaviz tree); None for a tree of read counts (its first level sums to about the root)."""
    if not (depth > 0).any():
        return None
    root = values[(depth == 0).values].sum(axis=0)
    kids = values[(depth == depth[depth > 0].min()).values].sum(axis=0)
    ok = (root > 0) & (kids > 0)
    if not ok.any():
        return None
    med_kids, med_root = float(kids[ok].median()), float(root[ok].median())
    for scale in (1.0, 100.0):
        if abs(med_kids - scale) <= 0.05 * scale and med_root > 5 * scale:
            return scale
    return None


def _fraction_scale(values: pd.DataFrame, depth: pd.Series) -> float | None:
    """1 or 100 when the taxon rows hold fractions (mostly not whole numbers, none above the scale) while the root
    row holds whole read counts well above it. Unlike _proportion_scale this needs no complete first level, so it
    also works on the first rows of a file, where a tree listed depth-first shows only one or two phyla."""
    taxa = values[(depth > 0).values].to_numpy(dtype=float)
    root = values[(depth == 0).values].to_numpy(dtype=float)
    pos = taxa[taxa > 0]
    if pos.size < 3 or root.size == 0 or not np.allclose(root, np.round(root)):
        return None
    if np.mean(~np.isclose(pos, np.round(pos))) < 0.5:           # read counts are whole numbers
        return None
    for scale in (1.0, 100.0):
        if pos.max() <= scale * (1 + 1e-6) and np.median(root[root > 0]) > 5 * scale:
            return scale
    return None


def biotaviz_values(raw: pd.DataFrame) -> str:
    """'read counts' or 'proportions' (taxon rows as proportions of each sample), '' if it cannot be told. `raw` may
    be the first rows of the file only (the drive list): then the first level can be incomplete, and fractions in
    the taxon rows next to whole reads in the root tell the proportions export apart."""
    try:
        values, depth, _, _, _ = _biotaviz_parts(raw)
    except Exception:
        return ""
    if values.empty or not (depth == 0).any():
        return ""
    return "proportions" if (_proportion_scale(values, depth) or _fraction_scale(values, depth)) else "read counts"


def read_biotaviz(raw: pd.DataFrame, rank: str, label: str = "") -> tuple[pd.DataFrame, list[str]]:
    """raw: the sheet read without header (all text). Returns (samples x taxa relative abundance at `rank`, notes).
    A tree of read counts is divided by the root (all reads of the sample); a tree whose taxon rows already hold
    proportions (the companion export, root = reads) is read as proportions. Both give the same profile."""
    if rank not in _RANK_POSITION:
        raise ValueError(f"Rank {rank!r} is not a Biotaviz level; use one of {sorted(_RANK_POSITION)}")
    values, depth, level, name, notes = _biotaviz_parts(raw, label)
    root = values[(depth == 0).values].sum(axis=0)
    if not (root > 0).any():
        raise ValueError(f"{label}: no root row with read counts ('1.  no - Root')")
    scale = _proportion_scale(values, depth)
    if scale:
        kids = values[(depth == depth[depth > 0].min()).values].sum(axis=0)
        root = pd.Series(scale, index=root.index).where((root > 0) & (kids > 0), 0.0)
        notes.append(f"{label}: the taxon rows hold proportions (a sample sums to {scale:g}), not read counts: "
                     "read as proportions")
    at_rank = values[(level == rank).values]
    taxa = name[(level == rank).values].values
    if at_rank.empty:
        raise ValueError(f"{label}: no rows of rank '{rank}' (levels found: {sorted(set(level.dropna()))})")
    mat = at_rank.groupby(taxa).sum().T                            # samples x taxa (reads, or proportions)
    rest = (root - mat.sum(axis=1)).clip(lower=0)
    if (rest > 0).any():
        mat["Unclassified"] = mat.get("Unclassified", 0) + rest
    empty = root.index[root <= 0]
    if len(empty):
        notes.append(f"{label}: {len(empty)} sample column(s) without reads skipped: {list(empty[:8])}")
    mat = mat.loc[root.index[root > 0]]
    mat.index = mat.index.astype(str).str.strip()
    return mat.div(root.loc[mat.index], axis=0), notes


def assemble_microbiome(tables: list, metadata_file
                        ) -> tuple[pd.DataFrame, pd.DataFrame, list[str], pd.DataFrame, dict]:
    """tables: [(samples x taxa relative abundance, {'file': name, 'study': study of its folder,
    'compartment': 'skin' | 'gut' | None from the file name})]. The samples are matched to the metadata file by
    sample_id; the study and site of a sample come from the metadata. Returns (matrix, metadata, notes,
    discrepancies) like load_studies, plus a table of the samples whose file contradicts the metadata, and
    {metadata sample_id: file it was read from}."""
    notes, flags = [], []
    if isinstance(metadata_file, pd.DataFrame):
        metadata_source = metadata_file.copy().astype(str).apply(lambda col: col.str.strip())
    else:
        metadata_source = pd.read_csv(metadata_file, dtype=str, keep_default_na=False)
        metadata_source = metadata_source.astype(str).apply(lambda col: col.str.strip())
    metadata_source.columns = [str(c).strip().lower() for c in metadata_source.columns]
    for c in ("sample_id", "site", "study"):
        if c not in metadata_source:
            metadata_source[c] = ""
    metadata_source = metadata_source.astype(str).apply(lambda col: col.str.strip())
    # skin or gut of a metadata row: its site, else a word in its site / sample source ('skin swab', 'faeces' ...).
    # Energy rows (blister / plasma / serum) are kept apart: they are never skin or gut. Check gut and the
    # energy words before skin, because 'blister perilesional' / 'blister non-lesional' contain 'lesion'.
    comp = metadata_source["site"].str.lower()
    hint = (metadata_source["site"] + " " + metadata_source.get("sample_source", "")).str.lower()
    other = hint.str.contains(r"blister|plasma|serum|blood")          # energy rows are never skin or gut
    comp = np.where(other, "",
                    np.where(comp.isin(COMPARTMENTS), comp,
                             np.where(hint.str.contains(GUT_PATTERN), "gut",
                                      np.where(hint.str.contains(r"skin|swab|nasal|nostril|lesion"), "skin", ""))))
    raw_site = metadata_source["site"].copy()
    metadata_source["site"] = comp
    tables = [(mat, info) for mat, info in tables if not mat.empty]
    all_samples = {str(x).strip().lower() for mat, _ in tables for x in mat.index}

    def lookup_on(col):
        out = {}
        for i, v in metadata_source[col].items():
            if v and v.lower() in all_samples:
                out.setdefault(v.lower(), []).append(i)
        return out
    by_col = {"sample_id": lookup_on("sample_id")}
    missing = all_samples - set(by_col["sample_id"])
    if missing:             # the sample names of a file may be in another metadata column (sequencing id ...)
        best = max(((c, lookup_on(c)) for c in metadata_source.columns
                    if c not in ("sample_id", "study", "subject", "site") and not c.startswith("_")),
                   key=lambda cl: len(set(cl[1]) & missing), default=(None, {}))
        if best[0] and set(best[1]) & missing:
            by_col[best[0]] = best[1]
            notes.append(f"{len(set(best[1]) & missing)} microbiome sample name(s) are not a metadata sample_id but are "
                         f"in the metadata column '{best[0]}': matched on that column")
            fill = [i for v, rows in best[1].items() if v in missing for i in rows
                    if not metadata_source.at[i, "sample_id"]]
            for i in fill:                                      # a row without sample_id gets the sample name
                metadata_source.at[i, "sample_id"] = metadata_source.at[i, best[0]]
    lookup = {}
    for col, found in by_col.items():
        for v, rows in found.items():
            if col != "sample_id" and v in by_col["sample_id"]:
                continue
            for i in rows:
                lookup.setdefault(v, []).append((i, metadata_source.at[i, "sample_id"],
                                                 metadata_source.at[i, "study"], metadata_source.at[i, "site"]))
    # (Recovery of data-file samples missing from the metadata is done in load_bundle_drive,
    # before the combined metadata file is written, so the file and the loaded data agree.)
    # a sample is identified by study + sample_id: the same id (e.g. a barcode) may be used in two studies
    parts, origin, seen, first_row, same_profile = [], {}, {}, {}, 0
    for mat, info in tables:
        rename, unknown = {}, []
        for sample in mat.index:
            hits = lookup.get(str(sample).strip().lower(), [])
            if hits and info.get("compartment"):          # rows without skin / gut: the file's part decides
                for i, _, _, c in hits:
                    if not c:
                        metadata_source.at[i, "site"] = info["compartment"]
                hits = [(i, sid, st, c or info["compartment"]) for i, sid, st, c in hits]
            no_site = [h for h in hits if h[3] not in COMPARTMENTS]
            hits = [h[1:] for h in hits if h[3] in COMPARTMENTS]
            if no_site and not hits:
                flags.append({"kind": "microbiome sample", "study": no_site[0][2], "item": sample, "field": "site",
                              "used": "", "values": f"metadata site '{raw_site.at[no_site[0][0]]}'",
                              "files": info["file"], "rule": "neither skin nor gut in the metadata or the file name "
                                                             "(set the part on Data setup): not used"})
                continue
            if info.get("study"):
                hits = [h for h in hits if h[1] == info["study"]] or hits
            if not hits:
                unknown.append(sample)
                continue
            if len(hits) > 1:
                flags.append({"kind": "microbiome sample", "study": info.get("study"), "item": sample,
                              "field": "study", "used": "", "values": "; ".join(f"{h[1]} ({h[2]})" for h in hits),
                              "files": info["file"], "rule": "sample id is in more than one study: not used"})
                continue
            sid, study, c = hits[0]
            if info.get("study") and study != info["study"]:
                flags.append({"kind": "microbiome sample", "study": study, "item": sid, "field": "study",
                              "used": study, "values": f"metadata {study}; folder CHDR{info['study']}",
                              "files": info["file"], "rule": "the metadata study is used"})
            if info.get("compartment") and c != info["compartment"]:
                flags.append({"kind": "microbiome sample", "study": study, "item": sid, "field": "site",
                              "used": c, "values": f"metadata {c}; file name suggests {info['compartment']}",
                              "files": info["file"], "rule": "the metadata site is used"})
            if (study, sid) in seen:
                first = seen[(study, sid)]
                fm, fs = first_row[(study, sid)]
                a, b = fm.loc[fs], mat.loc[sample]
                taxa = a.index.union(b.index)
                if float((a.reindex(taxa, fill_value=0) - b.reindex(taxa, fill_value=0)).abs().max()) <= SAME_PROFILE:
                    same_profile += 1                 # e.g. the read-count and the proportions export of one sample
                    continue
                flags.append({"kind": "microbiome sample", "study": study, "item": sid, "field": "file",
                              "used": first, "values": f"{first}; {info['file']}",
                              "files": f"{first}; {info['file']}", "rule": "in two files: the first is used"})
                continue
            rename[sample] = (study, sid)
            seen[(study, sid)] = info["file"]
            first_row[(study, sid)] = (mat, sample)
            origin.setdefault(sid, info["file"])
        if unknown:
            notes.append(f"{info['file']}: {len(unknown)} sample(s) are not a skin or gut sample_id of the metadata "
                         f"and were not used, e.g. {list(unknown[:6])}")
        if rename:
            keep = mat.loc[list(rename)]
            keep.index = pd.MultiIndex.from_tuples([rename[s] for s in keep.index], names=["study", "sample"])
            parts.append(keep)
    if same_profile:
        notes.append(f"{same_profile} sample(s) are in two files with the same profile (e.g. a read-count and a "
                     "proportions export of the same samples): the first file is used (read counts first)")
    if not parts:
        some = sorted(all_samples)[:4]
        ids = metadata_source.loc[metadata_source["sample_id"].ne(""), "sample_id"].tolist()[:4]
        raise ValueError(f"none of the {len(all_samples)} microbiome sample names (e.g. {some}) is a sample id of "
                         f"a skin or gut row in the metadata used (sample_ids there e.g. {ids}). Check that the "
                         f"study's metadata folder has the metadata of these samples.")
    combined = pd.concat(parts, axis=0).fillna(0.0)
    metadata_source = metadata_source.apply(E.blank_to_nan)          # blanks -> missing, as read_csv gives
    studies = sorted(set(combined.index.get_level_values("study")))
    matrices, frames = [], []
    for study in studies:
        md, study_notes = standardize_study_metadata(metadata_source, study)
        notes.extend(study_notes)
        of_study = combined.xs(study, level="study")                 # this study's samples only
        has = md["sample"].isin(of_study.index)
        if (~has).any():
            miss = md.loc[~has]
            notes.append(f"[{study}] {int((~has).sum())} metadata sample(s) have no microbiome data in the loaded files "
                         f"(by site: {miss['site'].value_counts().to_dict()}); e.g. {miss['sample'].tolist()[:8]}")
        md = md.loc[has]
        m = of_study.loc[md["sample"].tolist()]
        m.index = md.index
        matrices.append(m)
        frames.append(md)
    mat = pd.concat(matrices, axis=0).fillna(0.0)
    mat = mat.loc[:, (mat > 0).any(axis=0)]
    return mat.div(mat.sum(axis=1), axis=0), pd.concat(frames, axis=0), notes, pd.DataFrame(flags), origin


def standardize_study_metadata(
    metadata: pd.DataFrame,
    study: str,
) -> tuple[pd.DataFrame, list[str]]:
    """Skin rows keep their lesion_status as site; gut rows get site 'gut' (no skin type)."""
    study_rows = metadata[
        metadata["study"].astype(str).str.strip() == study
    ]
    compartment_all = study_rows["site"].fillna("").astype(str).str.strip().str.lower()
    rows = study_rows[compartment_all.isin(COMPARTMENTS)].copy()
    compartment = compartment_all.loc[rows.index]

    if rows.empty:
        raise ValueError(f"No skin or gut metadata rows found for study {study}")

    # a skin row without a lesion status cannot be placed (lesional / non-lesional / nostril): leave that row out
    # with a note, instead of stopping the whole study
    pre_notes = []
    no_status = compartment.eq("skin") & rows["lesion_status"].fillna("").astype(str).str.strip().eq("")
    # a healthy volunteer's skin row without a lesion status is healthy skin (there is no lesion to place)
    healthy_row = rows["group"].fillna("").astype(str).str.strip().str.lower().isin(E.HEALTHY_LABELS)
    if (no_status & healthy_row).any():
        rows.loc[no_status & healthy_row, "lesion_status"] = "healthy"
        pre_notes.append(f"[{study}] {int((no_status & healthy_row).sum())} skin row(s) of healthy volunteers without "
                         f"a lesion_status: read as healthy skin")
        no_status = no_status & ~healthy_row
    if no_status.any():
        pre_notes.append(f"[{study}] {int(no_status.sum())} skin row(s) of the metadata have no lesion_status and are "
                         f"not used, e.g. {rows.loc[no_status, 'sample_id'].astype(str).tolist()[:6]}")
        rows, compartment = rows[~no_status], compartment[~no_status]
        if rows.empty:
            raise ValueError(f"No skin or gut metadata rows with a lesion status for study {study}")

    rows["sample_id"] = rows["sample_id"].astype(str).str.strip()
    if rows["sample_id"].duplicated().any():
        duplicates = rows.loc[
            rows["sample_id"].duplicated(keep=False), "sample_id"
        ].unique()
        raise ValueError(
            f"Duplicate sample IDs in study {study}: "
            f"{list(duplicates[:10])}"
        )

    subjects = rows["subject"].fillna("").astype(str).str.strip()
    subjects = subjects.where(subjects.ne(""), rows["sample_id"])
    subjects = subjects.map(lambda s: DS.own_subject(s, study))    # '1393_901_1394_902' in 2230 -> '901' (one patient)

    raw_groups = rows["group"].fillna("").astype(str).str.strip()

    # The disease group is a patient-level attribute. A subject's rows can still disagree (e.g. the only
    # healthy volunteer with faecal data has their gut row written as a disease group): resolve it to ONE
    # group per subject -- a subject's skin rows are authoritative, and 'healthy' beats a disease label --
    # instead of letting the mismatch propagate and failing the whole study. Case is preserved from the file
    # (only lower-cased for the 'healthy' test); 'healthy' itself is the engine's canonical form.
    def one_subject_group(frame):
        vals = [v for v in frame if v and v.lower() != "nan"]
        if not vals:
            return np.nan
        if any(v.lower() in E.HEALTHY_LABELS for v in vals):
            return E.HEALTHY
        key = min(v.lower() for v in vals)
        return next(v for v in vals if v.lower() == key)
    groups = subjects.map(lambda s: one_subject_group(raw_groups[subjects == s].tolist())).astype(object)
    groups = groups.where(groups.notna(), "unspecified").astype(str).str.strip()
    is_psoriasis = groups.str.lower().eq("psoriasis")

    stage = E.blank_to_nan(rows["stage"])          # blank cells -> missing, stays text

    # A patient's MF stage may differ over time and across lesions, and the per-sample stage of the
    # sequencing metadata is the authority: keep each sample's own stage (never averaged or de-duplicated
    # to one per patient). Blank stages stay missing (standardize_metadata fills healthy/unspecified).
    patient_stage = stage

    global_score = pd.to_numeric(rows["global_severity"].astype(object).map(
        lambda v: np.nan if pd.isna(v) else str(v).strip().replace(",", ".")), errors="coerce")
    patient_score = global_score.groupby(subjects).transform("max")
    patient_score = patient_score.where(is_psoriasis)
    # Global severity as a number for every disease group (PASI, mSWAT ...): the score of ONE visit. Every row
    # keeps the value written in it. A row without a value takes the value of the other rows of the same patient
    # at the same timepoint (as written in this file), only when those rows agree; it is never taken from
    # another timepoint. Healthy volunteers: 0.
    tp_raw = rows["timepoint"] if "timepoint" in rows else pd.Series("", index=rows.index)
    tp_key = tp_raw.astype(object).where(tp_raw.notna(), "").astype(str).str.strip()
    by_visit = global_score.groupby([subjects.to_numpy(dtype=object), tp_key.to_numpy(dtype=object)])
    lo, hi = by_visit.transform("min"), by_visit.transform("max")
    visit_score = global_score.where(global_score.notna(), hi.where(np.isclose(lo, hi)))
    visit_score = visit_score.mask(groups.str.lower().isin(E.HEALTHY_LABELS), 0.0)

    lesion_status = rows["lesion_status"].astype("string").str.strip().str.lower()
    lesion_status = lesion_status.replace({
        "rnos": "nostril",
        "non_lesional": "non-lesional",
        "nonlesional": "non-lesional",
    })
    site = lesion_status.mask(compartment.eq("gut"), "gut")
    site, lesion_rank, lesion_label, lesion_notes = rank_lesions(rows, subjects, site.astype(object), study)

    is_skin = compartment.eq("skin")
    body_site = rows["region_location"].where(is_skin, rows["region_location"].fillna("faecal"))

    standard = pd.DataFrame({
        "sample": rows["sample_id"],
        "patient": subjects,
        "group": groups,
        "site": site,
        "severity": patient_stage,
        "skin_type": rows["region"].where(is_skin),
        "timepoint": rows["timepoint"] if "timepoint" in rows else np.nan,
        "pasi": patient_score,
        "body_site": body_site,
        "lesion_rank": lesion_rank,
        "lesion": lesion_label,
        "local_severity": local_severity_values(rows, site),
        "global_severity": visit_score,
    })

    md, notes = E.standardize_metadata(standard, study)
    return md, pre_notes + lesion_notes + notes


def load_studies(
    rank: str = "species",
    data_root: str | Path = DATA_ROOT,
    metadata_path: str | Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    """Return (relative-abundance matrix, standardized metadata, notes) from the filtered Emu TSVs."""
    root = Path(data_root)
    metadata_file = find_metadata(root, metadata_path)
    metadata_source = pd.read_csv(metadata_file, dtype=str)
    metadata_source.columns = [str(column).strip().lower() for column in metadata_source.columns]

    required = {
        "sample_id", "study", "subject", "group", "site", "lesion_status",
        "region_location", "region", "global_severity", "stage",
    }
    missing = required - set(metadata_source.columns)
    if missing:
        raise ValueError(
            f"{metadata_file} is missing required column(s): "
            f"{', '.join(sorted(missing))}"
        )
    known_samples = set(metadata_source["sample_id"].dropna().astype(str).str.strip())

    matrices = []
    metadata_frames = []
    notes = []

    for study, relative_dirs in STUDIES.items():
        results_dirs = [root / relative_dir for relative_dir in relative_dirs]
        md, study_notes = standardize_study_metadata(metadata_source, study)
        notes.extend(study_notes)
        mat, ignored = load_filtered_rank(
            results_dirs,
            rank,
            set(md["sample"]),
            known_samples,
        )
        if ignored:
            notes.append(
                f"[{study}] Ignored {ignored} TSV(s) not present in the metadata"
            )

        has_output = md["sample"].isin(mat.index)
        if (~has_output).any():
            missing_md = md.loc[~has_output]
            by_site = missing_md["site"].value_counts().to_dict()
            examples = missing_md["sample"].tolist()[:10]
            notes.append(
                f"[{study}] {int((~has_output).sum())} sample(s) had no matching filtered TSV "
                f"(by site: {by_site}); examples: {examples}"
            )

        md = md.loc[has_output]
        mat = mat.loc[md["sample"].tolist()]
        mat.index = md.index

        matrices.append(mat)
        metadata_frames.append(md)

    combined_mat = pd.concat(matrices, axis=0).fillna(0.0)
    combined_mat = combined_mat.div(combined_mat.sum(axis=1), axis=0)
    combined_md = pd.concat(metadata_frames, axis=0)
    return combined_mat, combined_md, notes


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Load and check filtered skin and gut microbiome data."
    )
    parser.add_argument("--rank", default="species")
    parser.add_argument("--data-root", default=str(DATA_ROOT))
    parser.add_argument("--metadata", default=None)
    args = parser.parse_args()

    mat, md, notes = load_studies(
        rank=args.rank,
        data_root=args.data_root,
        metadata_path=args.metadata,
    )

    print(f"\nLoaded {len(md)} samples and {mat.shape[1]} taxa.")
    print("\nSamples by study, group, and site:")
    print(md.groupby(["study", "group", "site"]).size().to_string())

    gut = md[md["site"] == "gut"]
    print(f"\nLoaded gut samples: {len(gut)}")
    if len(gut):
        print(gut.groupby(["study", "group", "severity"]).size().to_string())

    healthy = md[md["group"].str.lower() == "healthy"]
    print(f"\nLoaded healthy samples: {len(healthy)}")
    print(healthy.groupby(["study", "site"]).size().to_string())

    for note in notes:
        print(f"NOTE: {note}")


if __name__ == "__main__":
    main()
