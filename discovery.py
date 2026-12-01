"""
discovery.py -- find the study data on the data drive (V2 automatic loading).

Layout (the drive is Z:\\ by default; set MULTIOMICS_DRIVE or change it on Data setup):

    Z:\\CHDR1806_SKINERGY_PSORIASIS\\          study folder: CHDR + study number + anything
        metadata\\  <metadata file(s)>          sample metadata of that study
        processed\\ <modality folder>\\ <data files, also in subfolders>

Every data file below processed\\ is listed on Data setup with the modality recognised from its CONTENT
(file names and formats can differ):
    microbiome  a Biotaviz table ('#class' / 'class id' tree, read counts per sample);
                skin or gut is taken from the metadata of every sample, the file / folder name ('gut', 'faeces',
                'skin', 'swab' ...) is only a hint that is checked against it
    energy      a table with succinate / fumarate / malate / isocitrate columns (blister fluid or plasma: from the
                file or folder name, else from a Site column, else you choose)
    ceramides   a long table with a ceramide column, or a wide one with ceramide names as columns
Nothing is loaded until you press Load (one file, or Load all).

Every data file has ONE metadata file (match_metadata picks it). The metadata files of the loaded data files are
combined (combine_metadata), in memory only: rows are matched on study + sample_id (rows without sample_id on
study + subject + site + lesion status + timepoint), a value missing in one file is taken from another, and where
files disagree the study's own file (the one in that study's CHDR folder) wins. Every disagreement is listed.
No other file is looked for or read.
"""
from __future__ import annotations

import collections
import io
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

import datasets as DS
import load_studies as L

DEFAULT_DRIVE = os.environ.get("MULTIOMICS_DRIVE", "Z:\\")
STUDY_FOLDER = re.compile(r"^CHDR[\s_\-]?(\d{4})", re.I)
DATA_EXT = (".xlsx", ".xlsm", ".xls", ".csv", ".tsv", ".txt")
MAX_DEPTH = 4                     # folders below a modality folder that are searched
MODALITIES = {"microbiome": "Microbiome", "ceramides": "Ceramides", "energy": "Energy metabolism",
              "unknown": "skip (not recognised)"}
PARTS = {"microbiome": ["from metadata", "skin", "gut"], "energy": ["blister", "plasma"], "ceramides": ["-"],
         "unknown": ["-"]}
GUT_WORDS = ("gut", "faec", "fec", "feces", "faeces", "stool", "fc")
SKIN_WORDS = ("skin", "swab", "nostril", "nasal", "nose", "lesion", "sk")
# THE list of energy metabolites: one copy, in energy_loader.py (add a new metabolite there).
from energy_loader import METABOLITES

# canonical metadata columns (as in meta_data_all_complete.csv) and other spellings found in metadata files
META_COLUMNS = ["sample_id", "study", "subject", "group", "site", "lesion_status", "region_location", "region",
                "global_severity", "stage", "timepoint", "local_severity"]
META_ALIASES = {"sample_id": ["sample_id", "sampleid", "sample", "sample_name", "sample_nr", "lcab_id"],
                "sample_source": ["sample_source", "sample_type", "specimen", "specimen_type"],
                "subject": ["subject", "subject_id", "subj_id", "subjid", "patient", "patient_id"],
                "timepoint": ["timepoint", "time_point", "visit", "sampling_time"],
                "lesion_status": ["lesion_status", "lesion", "location"],
                "global_severity": ["global_severity", "pasi_score", "mswat"],
                "local_severity": ["local_severity", "lesion_severity"]}


@dataclass
class Study:
    study: str
    path: Path
    metadata: list = field(default_factory=list)       # metadata files
    items: list = field(default_factory=list)          # data files (dicts, see scan)
    notes: list = field(default_factory=list)


# =============================================================== scanning
def _sub(folder: Path, name: str):
    try:
        return next((p for p in folder.iterdir() if p.is_dir() and p.name.lower() == name), None)
    except OSError:
        return None


def _files(folder: Path, depth=MAX_DEPTH):
    out = []
    try:
        entries = sorted(folder.iterdir(), key=lambda p: p.name.lower())
    except OSError:
        return out
    for p in entries:
        if p.name.startswith(("~$", ".")):
            continue
        if p.is_file() and p.suffix.lower() in DATA_EXT:
            out.append(p)
        elif p.is_dir() and depth > 0:
            out += _files(p, depth - 1)
    return out


def scan(drive: str) -> tuple[list, list]:
    """Study folders on the drive with their metadata and data files. Returns (studies, notes)."""
    root = Path(str(drive).strip().strip('"') or DEFAULT_DRIVE)
    notes = []
    if not root.is_dir():
        return [], [f"data drive / folder not found: {root}"]
    studies = []
    for folder in sorted((p for p in root.iterdir() if p.is_dir()), key=lambda p: p.name.lower()):
        m = STUDY_FOLDER.match(folder.name)
        if not m:
            continue
        st = Study(m.group(1), folder)
        meta = _sub(folder, "metadata")
        proc = _sub(folder, "processed")
        if meta is None:
            st.notes.append(f"{folder.name}: no 'metadata' folder")
        else:
            st.metadata = _files(meta)
        if proc is None:
            st.notes.append(f"{folder.name}: no 'processed' folder")
        else:
            for f in _files(proc):
                rel = f.relative_to(proc)
                modality_folder = rel.parts[0] if len(rel.parts) > 1 else ""
                st.items.append(classify(f, st.study, modality_folder, folder.name))
        studies.append(st)
    if not studies:
        notes.append(f"no study folders (CHDR<number>...) in {root}")
    return studies, notes


# =============================================================== recognising a file
def read_head(path: Path, nrows=40) -> dict:
    """First rows of every sheet (Excel) or of the text, without header, as text: {sheet: DataFrame}."""
    suffix = path.suffix.lower()
    if suffix in (".xlsx", ".xlsm"):
        from openpyxl import load_workbook
        wb = load_workbook(path, read_only=True, data_only=True)
        out = {}
        for ws in wb.worksheets:
            rows = []
            for i, row in enumerate(ws.iter_rows(values_only=True)):
                if i >= nrows:
                    break
                rows.append(["" if v is None else str(v) for v in row])
            if rows:
                width = max(len(r) for r in rows)
                out[ws.title] = pd.DataFrame([r + [""] * (width - len(r)) for r in rows])
        wb.close()
        return out
    if suffix == ".xls":
        return {k: v.astype(str) for k, v in pd.read_excel(path, sheet_name=None, header=None, nrows=nrows,
                                                            dtype=str).items()}
    with open(path, "rb") as fh:
        text = fh.read(200_000).decode("utf-8-sig", errors="replace")
    lines = text.splitlines()[:nrows]
    sep = _sep(lines[0] if lines else "")
    return {"": pd.read_csv(io.StringIO("\n".join(lines)), sep=sep, header=None, dtype=str,
                            on_bad_lines="skip", engine="python").fillna("")}


def _sep(header: str) -> str:
    return "\t" if "\t" in header else ";" if ";" in header else ","


def _words(text: str) -> set:
    return set(re.findall(r"[a-z]+", str(text).lower()))


def hint(text: str, words) -> bool:
    w = _words(text)
    return any(x in w or any(t.startswith(x) for t in w if len(x) > 2) for x in words)


def classify(path: Path, study: str, modality_folder: str, study_folder: str) -> dict:
    """What a data file holds, from its content (and its name for skin / gut and blister / plasma)."""
    item = {"id": str(path), "path": str(path), "study": study, "study folder": study_folder,
            "modality folder": modality_folder, "file": path.name, "sheet": None, "modality": "unknown",
            "part": "-", "why": "", "size kB": round(path.stat().st_size / 1024, 1) if path.exists() else np.nan}
    name_text = f"{modality_folder} {path.stem}"
    try:
        heads = read_head(path)
    except Exception as exc:                                             # unreadable: listed, not loadable
        item["why"] = f"cannot read: {exc}"
        return item
    for sheet, head in heads.items():
        kind, why = _kind_of(head)
        if kind != "unknown":
            item.update(modality=kind, why=why, sheet=sheet or None)
            break
    else:
        item["why"] = "no Biotaviz tree, metabolite or ceramide columns found"
    if item["modality"] == "microbiome":
        gut, skin = hint(name_text, GUT_WORDS), hint(name_text, SKIN_WORDS)
        item["part"] = "gut" if gut and not skin else "skin" if skin and not gut else "from metadata"
    elif item["modality"] == "energy":
        low = name_text.lower()
        item["part"] = "plasma" if "plasma" in low or "serum" in low else "blister"
    return item


def _kind_of(head: pd.DataFrame) -> tuple[str, str]:
    if L.looks_like_biotaviz(head):
        return "microbiome", "Biotaviz tree"
    cells = {re.sub(r"[\s\-]+", "_", str(v).strip().lower()) for v in head.iloc[:5].values.ravel() if str(v).strip()}
    if any(m in cells for m in METABOLITES):
        return "energy", "metabolite columns (" + ", ".join(m for m in METABOLITES if m in cells) + ")"
    if "ceramide" in cells or "ceramides" in cells:
        return "ceramides", "ceramide column"
    from ceramide_loader import parse_ceramide
    named = [c for c in cells if parse_ceramide(c).get("cer_class", "unknown") != "unknown"]
    if len(named) >= 3:
        return "ceramides", f"{len(named)} ceramide names as columns"
    return "unknown", ""


def read_full(path: str, sheet=None) -> pd.DataFrame:
    """The whole table as text, with its header row (sheet: Excel sheet name)."""
    p = Path(path)
    if p.suffix.lower() in (".xlsx", ".xlsm", ".xls"):
        return pd.read_excel(p, sheet_name=sheet or 0, dtype=str)
    with open(p, "rb") as fh:
        text = fh.read().decode("utf-8-sig", errors="replace")
    return pd.read_csv(io.StringIO(text), sep=_sep(text.split("\n", 1)[0]), dtype=str)


def read_raw(path: str, sheet=None) -> pd.DataFrame:
    """The whole table as text WITHOUT header (Biotaviz)."""
    p = Path(path)
    if p.suffix.lower() in (".xlsx", ".xlsm", ".xls"):
        return pd.read_excel(p, sheet_name=sheet or 0, dtype=str, header=None)
    with open(p, "rb") as fh:
        text = fh.read().decode("utf-8-sig", errors="replace")
    return pd.read_csv(io.StringIO(text), sep=_sep(text.split("\n", 1)[0]), dtype=str, header=None)


# =============================================================== NGID (multi-sheet) metadata workbooks
# The microbiome metadata files are NGID workbooks with one sheet per entity
# (Investigation, Study, ObservationUnit, 'Sample - NGID', Assay). The sample rows of interest
# are on the 'Sample - NGID' sheet; reading sheet 0 (Investigation) gives junk rows.
# The sample id used is the sheet's own 'sequencing_id' (the DS##NBD## id of the Biotaviz files), else the sample
# identifier itself when it holds a DS##NBD## id:
#   1806  CMD00304_DS00NBD01      -> strip the prefix        -> DS00NBD01
#   1947  1394_DS00NBD02          -> strip the prefix        -> DS00NBD02
# Any other id (e.g. a hex swab barcode 1393_0000ABC01) is kept as written: such a sample is matched on patient +
# site + timepoint only. Only the metadata file itself is read: no mapping table or other file is looked for.
_DS_RE = re.compile(r"^DS\d+NBD\d+$", re.I)


def _bridged_id(raw: str) -> tuple[str, str]:
    """(canonical DS id, how it was read)."""
    s = str(raw).strip()
    if _DS_RE.match(s):
        return s.upper(), "as written"
    # prefixed: CMD00304_DS00NBD01 / 1394_DS00NBD02
    m = re.match(r"^[A-Za-z0-9]+_+(DS\d+NBD\d+)$", s, re.I)
    if m:
        return m.group(1).upper(), "prefix stripped"
    return s.upper(), "unrecognised"


_LESION_STATUS = {"l1": "lesional", "l2": "lesional", "l3": "lesional", "lesional": "lesional",
                  "lesion": "lesional", "nl": "non-lesional", "non-lesional": "non-lesional",
                  "nonlesional": "non-lesional", "rnos": "nostril", "rnose": "nostril",
                  "nasal": "nostril", "nose": "nostril", "healthy": "healthy", "hv": "healthy"}
_MF_STAGES = {"ia", "ib", "iia", "iib", "iiia", "iiia1", "iiia2", "iva", "iva1", "iva2",
              "fmf", "sezary", "mf"}


def _derive_group_stage(study: str, diagnosis: str, lesion_type: str) -> tuple[str, str]:
    """(group, stage) of a sample from the NGID sheet's diagnosis / lesion_type.
    1806 = psoriasis / healthy (no MF stage); 1947 / 2230 = MF (stage = the MF diagnosis) or healthy."""
    diag = diagnosis.strip().lower()
    lt = lesion_type.strip().lower()
    if lt in ("healthy", "hv") or diag in ("healthy", "hv"):
        return "healthy", ""
    if diag == "psoriasis":
        return "psoriasis", ""
    if diag in _MF_STAGES or lt in ("mf",):
        stage = diagnosis.strip() if diag in _MF_STAGES else ""
        return "MF", stage
    return "", ""


def read_ngid_metadata(path: str, study: str) -> tuple[pd.DataFrame, list]:
    """The 'Sample - NGID' sheet of an NGID workbook as a flat metadata frame (one row per sample),
    with the sample IDs bridged to the DS##NBD## sequencing IDs of the Biotaviz files.
    Returns (frame, notes). Empty frame if the file is not an NGID workbook."""
    p = Path(path)
    if p.suffix.lower() not in (".xlsx", ".xlsm"):
        return pd.DataFrame(), []
    from openpyxl import load_workbook
    wb = load_workbook(p, read_only=True, data_only=True)
    sn = next((s for s in wb.sheetnames if re.match(r"(?i)^sample", s)), None)
    if sn is None:
        wb.close()
        return pd.DataFrame(), []
    ws = wb[sn]
    it = ws.iter_rows(values_only=True)
    try:
        hdr = [re.sub(r"[\s\-]+", "_", str(h).strip().lower()) if h is not None else "" for h in next(it)]
    except StopIteration:
        wb.close()
        return pd.DataFrame(), []
    col = {h: i for i, h in enumerate(hdr) if h}
    need = "sample_identifier"
    if need not in col:
        wb.close()
        return pd.DataFrame(), []
    notes = []
    rows = []
    other_study = []                       # observation units with only another study's patient number
    bridged = collections.Counter()
    for r in it:
        raw = r[col[need]]
        if raw is None or not str(raw).strip():
            continue
        get = lambda name: (str(r[col[name]]).strip() if name in col and col[name] < len(r) and r[col[name]] is not None else "")
        # the workbook's own 'sequencing_id' column (the DS##NBD## id) first, else the sample identifier
        seq = get("sequencing_id")
        if re.match(r"^[A-Za-z0-9]*DS\d+NBD\d+$", str(seq).strip(), re.I):
            m = re.search(r"(DS\d+NBD\d+)$", str(seq).strip(), re.I)
            ds, how = m.group(1).upper(), "sequencing_id column"
        else:
            ds, how = _bridged_id(raw)
        bridged[how] += 1
        ou = get("observation_unit_identifier")
        src = get("sample_source").lower()
        # site: gut / blister / plasma first (energy), then skin (lesion words contain 'lesion' too)
        if re.search(L.GUT_PATTERN, src):
            site = "gut"
        elif "blister" in src:
            site = "blister"
        elif re.search(r"plasma|serum|blood", src):
            site = "plasma"
        elif re.search(r"skin|swab|nostril|nasal|lesion", src):
            site = "skin"
        else:
            site = ""
        # patient number: the number after the study's own prefix (dual OUs like 1393_901_1394_902 carry both; see
        # datasets.STUDY_ID_PREFIXES). An OU with only another study's number is a different numbering: no patient.
        subject = ""
        numbers = DS.study_numbers(ou)
        if study in numbers:
            subject = numbers[study]
        elif numbers:
            other_study.append(ou)
        elif ou:
            nums = re.findall(r"\d+", ou)
            subject = nums[-1] if nums else ou
        les = get("lesion_site").lower()
        lesion_status = _LESION_STATUS.get(les, _LESION_STATUS.get(les.split(" ")[0], ""))
        nr = re.match(r"^(?:l|le|x)(\d+)$", les)                 # L1 / L2: the lesion number (L1 = most severe
        lesion_nr = nr.group(1) if nr else ""                      # when the local severity values are equal)
        diag = get("diagnosis")
        lt = get("lesion_type")
        group, stage = _derive_group_stage(study, diag, lt)
        # local severity is a skin-lesion attribute: keep it only for skin / blister rows; a faecal or plasma
        # sample has no lesion, so its value (often a spurious 0 in the book) is dropped -> NaN downstream.
        local_sev = get("local_severity") if site in ("skin", "blister") else ""
        rows.append({
            "sample_id": ds, "raw_id": str(raw).strip(), "study": study, "subject": subject,
            "observation_unit": ou,                  # kept: it links a patient in two studies (datasets._link_persons)
            "site": site, "sample_source": get("sample_source"), "lesion_status": lesion_status,
            "lesion_number": lesion_nr,
            "timepoint": get("visit") or get("sampling_time") or get("occ") or get("occasion"),
            "group": group, "stage": stage,
            "global_severity": get("global_severity"), "local_severity": local_sev,
            "diagnosis": diag, "lesion_type": lt,
            "fitzpatrick_score": get("fitzpatrick_score") or get("fitzpatrick"),
            "region_location": get("geographic_location_(country_and_or_sea)") or get("geographic_location"),
            "batch": get("sequencing_batch"), "_files": p.name, "_bridged": how,
        })
    wb.close()
    if not rows:
        return pd.DataFrame(), notes
    df = pd.DataFrame(rows)
    unrec = int(bridged.get("unrecognised", 0))
    if unrec:
        ex = df.loc[df["_bridged"] == "unrecognised", "raw_id"].tolist()[:5]
        notes.append(f"[metadata] {p.name}: {unrec} sample id(s) are not a DS##NBD## id and the row has no "
                     f"sequencing_id (e.g. {ex}); they will only match on patient + site + timepoint")
    if other_study:
        notes.append(f"[metadata] {p.name}: {len(other_study)} row(s) have only another study's patient number in "
                     f"observation_unit_identifier (e.g. {other_study[:3]}); in study {study} that number can be a "
                     f"different person, so their patient is left blank (matched by sample id only)")
    return df, notes


# =============================================================== which metadata files belong to the loaded data
def cell_values(path: str) -> frozenset:
    """Every non-empty cell of a metadata file, lower case (to find the files that hold a data file's sample ids)."""
    try:
        p = Path(path)
        if p.suffix.lower() in (".xlsx", ".xlsm"):
            from openpyxl import load_workbook
            wb = load_workbook(p, read_only=True, data_only=True)
            if any(re.match(r"(?i)^sample", s) for s in wb.sheetnames):
                m = re.search(r"CHDR\s*[_\-]?(\d{4})", p.parent.parent.name) or re.search(r"CHDR\s*[_\-]?(\d{4})", p.parent.name)
                study = m.group(1) if m else ""
                df, _ = read_ngid_metadata(path, study)
                wb.close()
                if not df.empty:
                    vals = {_clean(v).lower() for v in df.values.ravel()}
                    return frozenset(v for v in vals if v)
        df = read_full(str(path))
    except Exception:
        return frozenset()
    vals = {_clean(v).lower() for v in df.values.ravel()}
    return frozenset(v for v in vals if v)


def _name_features(name: str) -> dict:
    """Name tokens used to match a data file to its metadata file by name: study number, location
    (skin / gut / blister / plasma), version (v1 / v2 — data V2 must pair with metadata V2), and the
    full token set (author, date — the other v1/v2 discriminators)."""
    low = str(name).lower()
    study = ""
    for n in ("1806", "1947", "2230"):
        if re.search(r"(?<!\d)" + n + r"(?!\d)", low):
            study = n
            break
    loc = ""
    if re.search(r"skin|swab|nostril|nasal|\bsk\b|lesion", low):
        loc = "skin"
    elif re.search(L.GUT_PATTERN, low):
        loc = "gut"
    elif "blister" in low:
        loc = "blister"
    elif re.search(r"plasma|serum", low):
        loc = "plasma"
    mv = re.findall(r"v(\d+)", low)
    version = max(int(x) for x in mv) if mv else None
    toks = {t for t in re.findall(r"[a-z0-9]{2,}", low)
            if t not in {"xlsx", "xls", "xlsm", "rel", "abs"}}
    return {"study": study, "loc": loc, "version": version, "toks": toks}


def _name_score(data_name: str, meta_name: str) -> float:
    d = _name_features(data_name)
    m = _name_features(meta_name)
    score = 0.0
    if d["study"] and d["study"] == m["study"]:
        score += 3.0
    if d["loc"] and d["loc"] == m["loc"]:
        score += 4.0
    # version: a data file labelled V2 must pair with the metadata V2 (and V1 with V1)
    if d["version"] is not None and m["version"] is not None:
        score += 2.5 if d["version"] == m["version"] else -2.5
    score += len(d["toks"] & m["toks"]) * 1.0
    return score


def match_metadata(chosen: list, studies: list, ids_of, values_of) -> tuple[list, pd.DataFrame, list]:
    """The metadata files to combine for the loaded data files `chosen`: for EACH loaded data file, the ONE
    metadata file that belongs to it. A file that holds sample ids of the data file (ids_of / values_of) wins over
    one that holds none; among those the most similar name wins (study number, skin / gut / blister / plasma,
    version V1 / V2, other words of the name), and on a tie the file of the data file's own study folder.
    So only the metadata table that actually describes a dataset is used, not every table in the study folder.
    Returns ([(path, folder study)], table data file -> metadata files, notes)."""
    all_meta = [(str(p), s.study) for s in studies for p in s.metadata]
    used, rows, notes = {}, [], []
    for it in chosen:
        dname = it.get("file", "")
        # candidates that share the dataset's study number (or, if none, any) and, if the dataset names a
        # location, that location too; then pick the most similar name.
        scored = []
        for p, st in all_meta:
            s = _name_score(dname, Path(p).name)
            own = (st == it["study"])
            scored.append((s + (1.0 if own else 0.0), own, p, st))
        ids = ids_of(it)
        # a metadata file that holds none of the file's sample ids never wins over one that holds some of them;
        # among the files that do (or when the ids are unknown) the most similar name wins, as before
        holds = {p: bool(ids & values_of(p)) for _, _, p, _ in scored} if ids else {}
        scored.sort(key=lambda x: (-int(holds.get(x[2], False)), -x[0], -int(x[1])))
        best = scored[0] if scored else (0.0, False, None, None)
        if best[2] is None:
            notes.append(f"[metadata] {dname}: no metadata file found for it")
        else:
            used.setdefault(best[2], best[3])
            n_hit = len(ids & values_of(best[2])) if ids else 0
            if ids and n_hit < len(ids):
                notes.append(f"[metadata] {dname}: metadata file {Path(best[2]).name} holds "
                             f"{n_hit} of its {len(ids)} sample ids ({len(ids) - n_hit} have no metadata row)")
        rows.append({"study": it["study"], "data file": dname,
                     "metadata files": Path(best[2]).name if best[2] else "none",
                     "sample ids found": f"{len([1 for i in ids if i in values_of(best[2])])} of {len(ids)}"
                     if (ids and best[2]) else ("-" if not ids else "0 of " + str(len(ids)))})
    return list(used.items()), pd.DataFrame(rows), notes


# =============================================================== combining the metadata files
def _std_columns(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df.columns = [re.sub(r"[\s\-]+", "_", str(c).strip().lower()) for c in df.columns]
    ren = {}
    for target, aliases in META_ALIASES.items():
        if target in df.columns:
            continue
        hit = next((a for a in aliases if a in df.columns and a not in ren), None)
        if hit:
            ren[hit] = target
    df = df.rename(columns=ren)
    return df.loc[:, ~pd.Index(df.columns).duplicated()]


def _clean(v) -> str:
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    s = str(v).strip()
    return "" if s.lower() in ("nan", "none", "<na>") else s


def _same(a: str, b: str) -> bool:
    if a == b:
        return True
    x, y = DS.to_number(pd.Series([a, b]))
    if pd.notna(x) and pd.notna(y):
        return bool(np.isclose(x, y))
    return a.strip().lower() == b.strip().lower()


def combine_metadata(files: list) -> tuple[pd.DataFrame, pd.DataFrame, list]:
    """files: [(path, study of its CHDR folder)]. Returns (combined metadata, discrepancies, notes).
    One row per study + sample_id (rows without sample_id: study + subject + site + lesion status + timepoint).
    A value missing in one file is taken from another; where files disagree the file of the study's own folder
    wins (if its files agree among themselves), else the value stays missing. Every disagreement is listed."""
    notes, frames = [], []
    for path, folder_study in files:
        df = pd.DataFrame()
        # NGID workbooks (multi-sheet) hold their sample rows on the 'Sample - NGID' sheet
        try:
            df, nnotes = read_ngid_metadata(path, folder_study)
            notes += nnotes
        except Exception:
            df = pd.DataFrame()
        if df.empty:
            try:
                raw = read_full(str(path))
            except Exception as exc:
                notes.append(f"[metadata] {Path(path).name}: cannot read ({exc})")
                continue
            df = _std_columns(raw).astype(object)
        else:
            df = df.astype(object)
        if "study" not in df:
            df["study"] = folder_study
        df["study"] = df["study"].map(_clean).map(lambda v: DS.norm_study(v) if v else folder_study)
        df["_file"] = Path(path).name
        df["_own"] = df["study"].eq(folder_study)
        df["_order"] = len(frames)
        frames.append(df)
        notes.append(f"[metadata] {Path(path).parent.parent.name}/{Path(path).name}: {len(df)} rows "
                     f"(studies {', '.join(sorted(df['study'].unique()))})")
    if not frames:
        raise FileNotFoundError("no readable metadata file")
    allrows = pd.concat(frames, ignore_index=True, sort=False)
    for c in META_COLUMNS:
        if c not in allrows:
            allrows[c] = ""
    data_cols = [c for c in allrows.columns if not c.startswith("_")]
    for c in data_cols:
        allrows[c] = allrows[c].map(_clean)
    flags = _unify_subjects(allrows, notes)
    sid = allrows["sample_id"]
    alt = ("row:" + allrows["subject"] + "|" + allrows["site"].str.lower() + "|" + allrows["lesion_status"].str.lower()
           + "|" + allrows["timepoint"])
    allrows["_key"] = allrows["study"] + "|" + sid.where(sid.ne(""), alt)

    merged = []
    for key, g in allrows.groupby("_key", sort=False):
        row = {}
        for c in data_cols:
            vals = [(v, f, o) for v, f, o in zip(g[c], g["_file"], g["_own"]) if v != ""]
            if not vals:
                row[c] = ""
                continue
            distinct = []
            for v, _, _ in vals:
                if not any(_same(v, d) for d in distinct):
                    distinct.append(v)
            if len(distinct) == 1:
                row[c] = distinct[0]
                continue
            own = [v for v, _, o in vals if o]
            own_distinct = []
            for v in own:
                if not any(_same(v, d) for d in own_distinct):
                    own_distinct.append(v)
            if len(own_distinct) == 1:
                used, rule = own_distinct[0], "the study's own file"
            else:
                used, rule = "", ("the study's own file disagrees with itself: left missing" if own_distinct
                                  else "no file of the study's own folder has it: left missing")
            row[c] = used
            flags.append({"kind": "same sample in several rows" if g["_file"].nunique() == 1 else "between files",
                          "study": g["study"].iloc[0], "item": key.split("|", 1)[1], "field": c, "used": used,
                          "values": "; ".join(f"{v} ({f})" for v, f, _ in vals), "files": ", ".join(g["_file"].unique()),
                          "rule": rule})
        row["_files"] = ", ".join(g["_file"].unique())
        merged.append(row)
    combined = pd.DataFrame(merged)
    combined = combined[META_COLUMNS + [c for c in combined.columns if c not in META_COLUMNS]]
    # Only the metadata files given are used: no other (reference) file is looked for or read.
    flags += _patient_level_flags(combined)          # keep the between-file and patient-id flags gathered above
    disc = pd.DataFrame(flags, columns=["kind", "study", "item", "field", "used", "values", "files", "rule"])
    n_multi = int((allrows.groupby("_key")["_file"].nunique() > 1).sum())
    notes.append(f"[metadata] combined {len(allrows)} rows of {len(frames)} file(s) into {len(combined)} samples"
                 + (f"; {n_multi} sample(s) are in more than one file" if n_multi else "")
                 + (f"; {len(disc)} discrepancies (see the list on Data setup)" if len(disc) else "; no discrepancies"))
    # 1806 has no MF patients: any MF group on a 1806 row is an artifact. Clear it to the patient's actual group.
    mf_1806 = (combined["study"].astype(str).str.strip() == "1806") & \
              (combined["group"].astype(str).str.strip().str.lower() == "mf")
    if mf_1806.any():
        for subj in combined.loc[mf_1806, "subject"].unique():
            others = combined[(combined["study"].astype(str).str.strip() == "1806") &
                              (combined["subject"].astype(str) == subj) &
                              (combined["group"].astype(str).str.strip().str.lower().isin(["psoriasis", "healthy"]))]
            fix = others["group"].iloc[0] if len(others) else "psoriasis"
            combined.loc[mf_1806 & (combined["subject"].astype(str) == subj), "group"] = fix
            combined.loc[mf_1806 & (combined["subject"].astype(str) == subj), "stage"] = ""
        notes.append(f"[metadata] {int(mf_1806.sum())} 1806 row(s) had a spurious MF group "
                     f"(1806 has no MF patients); set to the patient's actual group")
    return combined, disc, notes


def _unify_subjects(allrows: pd.DataFrame, notes: list) -> list:
    """One spelling per patient across the metadata files of a study. The patients of the rows that have a group
    (the clinical metadata) are the reference; a subject of another file that is none of them is linked by its
    number when that fits exactly one reference patient (e.g. '200_AN' in the energy metadata = '200'), as the
    data files are linked (datasets.match_subjects). Changes allrows['subject'] in place; returns flags."""
    flags = []
    for study, g in allrows.groupby("study"):
        subj = g["subject"].map(lambda v: DS.norm_subject(v) if v else "")
        ref = set(subj[g["group"].ne("") & subj.ne("")])
        if not ref:
            continue
        keys = {r: DS._subject_keys(r, study) for r in ref}
        lookup = {}
        for rule in ("as written", "first number", "last number"):
            for r, k in keys.items():
                if rule in k:
                    lookup.setdefault((rule, k[rule]), set()).add(r)
        linked = {}
        for other in sorted(set(subj[subj.ne("")]) - ref):
            mine = DS._subject_keys(other, study)
            for rule_mine, rule_ref in (("as written", "first number"), ("first number", "as written"),
                                        ("first number", "first number"), ("last number", "last number")):
                hit = lookup.get((rule_ref, mine.get(rule_mine)), set())
                if len(hit) == 1:
                    linked[other] = next(iter(hit))
                    break
        if not linked:
            continue
        change = subj.isin(list(linked))
        for other, target in linked.items():
            files = ", ".join(sorted(set(g.loc[subj.eq(other), "_file"])))
            flags.append({"kind": "patient id", "study": study, "item": target, "field": "subject", "used": target,
                          "values": f"{other} ({files}); {target}", "files": files,
                          "rule": "the same patient number: the spelling of the clinical metadata is used"})
        allrows.loc[change[change].index, "subject"] = subj[change].map(linked)
        ex = next(iter(linked.items()))
        notes.append(f"[metadata] study {study}: {len(linked)} patient id(s) of other metadata files linked to the "
                     f"clinical metadata by number (e.g. '{ex[0]}' = '{ex[1]}')")
    return flags


def _patient_level_flags(m: pd.DataFrame) -> list:
    """Values that should be one per patient (group, stage) but differ between rows of the combined
    metadata. global_severity is NOT flagged: it legitimately varies per visit and per lesion, so a
    patient having different scores across visits is not a discrepancy."""
    out = []
    for field_, keys, rule in (
            ("group", ["study", "subject"], "one group per patient: skin rows first, 'healthy' wins"),
            ("stage", ["study", "subject"], "one stage per patient: the first in the file is used")):
        sub = m[m[field_].ne("") & m["subject"].ne("")]
        for k, g in sub.groupby(keys):
            distinct = []
            for v in g[field_]:
                if not any(_same(v, d) for d in distinct):
                    distinct.append(v)
            if len(distinct) > 1:
                vals = g.groupby(field_)["sample_id"].apply(lambda s: ", ".join(s.astype(str)[:4]))
                out.append({"kind": "within patient" if field_ != "global_severity" else "within visit",
                            "study": k[0], "item": " | ".join(map(str, k[1:])), "field": field_, "used": "",
                            "values": "; ".join(f"{v} (samples {s})" for v, s in vals.items()),
                            "files": ", ".join(sorted(set(", ".join(g["_files"]).split(", ")))), "rule": rule})
    return out
