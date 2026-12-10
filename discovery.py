"""
discovery.py -- find the study data on the data drive (V2 automatic loading).

Layout (the drive is Z:\\ by default; set MULTIOMICS_DRIVE or change it on Data setup):

    Z:\\CHDR1806_SKINERGY_PSORIASIS\\          study folder: CHDR + study number + anything
        metadata\\  <metadata file(s)>          sample metadata of that study
        processed\\ <modality folder>\\ <data files, also in subfolders>

Every data file below processed\\ is listed on Data setup with the modality recognised from its CONTENT
(file names and formats can differ). The modalities, and how each is recognised, are in modalities/ (one file
each); the first that recognises a sheet wins:
    microbiome  a Biotaviz table ('#class' / 'class id' tree, read counts per sample);
                skin or gut is taken from the metadata of every sample, the file / folder name ('gut', 'faeces',
                'skin', 'swab' ...) is only a hint that is checked against it
    energy      a table with succinate / fumarate / malate / isocitrate columns (blister fluid or plasma: from the
                file or folder name, else from a Site column, else you choose)
    ceramides   a long table with a ceramide column, or a wide one with ceramide names as columns
Nothing is loaded until you press Load (one file, or Load all).

Every data file has ONE metadata file, the newest version (match_metadata picks it). The metadata files of all data
files of the loaded studies (also of modalities that are not loaded) are combined (combine_metadata), in memory only: rows are matched on study + sample_id (rows without sample_id on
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
import modalities as R
import study_config as SC

DEFAULT_DRIVE = os.environ.get("MULTIOMICS_DRIVE", "Z:\\")
STUDY_FOLDER = re.compile(r"^CHDR[\s_\-]?(\d{4})", re.I)
DATA_EXT = (".xlsx", ".xlsm", ".xls", ".csv", ".tsv", ".txt")
MAX_DEPTH = 4                     # folders below a modality folder that are searched

# canonical metadata columns (as in meta_data_all_complete.csv) and other spellings found in metadata files
META_COLUMNS = ["sample_id", "study", "subject", "group", "site", "lesion_status", "region_location", "region",
                "global_severity", "stage", "timepoint", "local_severity"]
META_ALIASES = {"sample_id": ["sample_id", "sampleid", "sample", "sample_name", "sample_nr", "lcab_id"],
                "sample_source": ["sample_source", "sample_type", "specimen", "specimen_type"],
                # the sequencing run or measurement plate of a sample (batch.py)
                "batch": ["batch", "sequencing_batch", "sequencing_run", "run_id", "plate", "plate_id"],
                "subject": ["subject", "subject_id", "subj_id", "subjid", "patient", "patient_id"],
                "timepoint": ["timepoint", "time_point", "visit", "sampling_time"],
                "lesion_status": ["lesion_status", "lesion", "location"],
                "global_severity": ["global_severity", "pasi_score", "mswat"],
                "local_severity": ["local_severity", "lesion_severity"],
                # the patient's study treatment (empty for healthy volunteers and observational studies)
                "treatment": ["treatment", "therapy", "study_treatment", "treatment_arm", "intervention",
                              "study_drug"]}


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


_BACKUP = re.compile(r"back[\s_\-]?up", re.IGNORECASE)


def is_backup(name: str) -> bool:
    """A file named as a backup copy ('..._backup_...'): never a metadata file to use, even when it is the most
    recently modified of the files holding a data file's ids (match_metadata)."""
    return bool(_BACKUP.search(Path(str(name)).stem))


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
        if st.study not in SC.studies():
            st.notes.append(f"{folder.name}: study {st.study} is new (not in studies.toml). It loads: timepoints are "
                            "guessed from its labels and the disease from its group labels. Hermes adds it to "
                            "studies.toml (intake.py, intake/README.md).")
        meta = _sub(folder, "metadata")
        proc = _sub(folder, "processed")
        if meta is None:
            st.notes.append(f"{folder.name}: no 'metadata' folder")
        else:
            files = _files(meta)
            st.metadata = [f for f in files if not is_backup(f.name)]
            skipped = [f.name for f in files if is_backup(f.name)]
            if skipped:
                st.notes.append(f"[metadata] {folder.name}: {len(skipped)} metadata file(s) with 'backup' in the name "
                                f"are not used: {', '.join(skipped)}")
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


def classify(path: Path, study: str, modality_folder: str, study_folder: str) -> dict:
    """What a data file holds, from its content (modalities.recognise), and its part (skin / gut, blister / plasma)
    from its folder and file name."""
    item = {"id": str(path), "path": str(path), "study": study, "study folder": study_folder,
            "modality folder": modality_folder, "file": path.name, "sheet": None, "modality": R.UNKNOWN,
            "part": "-", "why": "", "size kB": round(path.stat().st_size / 1024, 1) if path.exists() else np.nan}
    name_text = f"{modality_folder} {path.stem}"
    try:
        heads = read_head(path)
    except Exception as exc:                                             # unreadable: listed, not loadable
        item["why"] = f"cannot read: {exc}"
        return item
    for sheet, head in heads.items():
        kind, why = R.recognise(head)
        if kind != R.UNKNOWN:
            item.update(modality=kind, why=why, sheet=sheet or None)
            break
    else:
        item["why"] = R.not_recognised_text()
    if item["modality"] != R.UNKNOWN:
        item["part"] = R.part_of(item["modality"], name_text)
    return item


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


def _derive_group_stage(study: str, diagnosis: str, lesion_type: str) -> tuple[str, str]:
    """(group, stage) of a sample from the NGID sheet's diagnosis / lesion_type: the disease of studies.toml whose
    labels or stages hold it (a stage label is kept as the stage, e.g. MF IA), or healthy."""
    diag = diagnosis.strip().lower()
    lt = lesion_type.strip().lower()
    if lt in ("healthy", "hv") or diag in ("healthy", "hv"):
        return "healthy", ""
    for disease, labels in SC.disease_labels().items():
        stages = SC.disease_stages(disease)
        if diag in stages or diag in labels or diag == disease.lower() or lt in labels:
            return disease, (diagnosis.strip() if diag in stages else "")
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
    healthy_skin = collections.Counter()   # lesion_site codes of healthy volunteers' skin read as healthy skin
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
        elif re.search(r"skin|swab|nostril|nasal|lesion|tape", src):    # a tape strip (ceramides) is skin too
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
        elif get("subject"):                     # no observation unit: the sheet's own subject column
            subject = DS.study_numbers(get("subject")).get(study, get("subject"))
        les = get("lesion_site").lower()
        lesion_status = _LESION_STATUS.get(les, _LESION_STATUS.get(les.split(" ")[0], ""))
        nr = re.match(r"^(?:l|le|x)(\d+)$", les)                 # L1 / L2: the lesion number (L1 = most severe
        lesion_nr = nr.group(1) if nr else ""                      # when the local severity values are equal)
        diag = get("diagnosis")
        lt = get("lesion_type")
        group, stage = _derive_group_stage(study, diag, lt)
        if site == "skin" and not lesion_status:
            # the swab label can say what lesion_site does not
            swab = next((get(c).lower() for c in ("swab_label", "swablabel", "swap_label", "swaplabel") if get(c)), "")
            lesion_status = _LESION_STATUS.get(swab, _LESION_STATUS.get(swab.split(" ")[0], "")) if swab else ""
        if site == "skin" and not lesion_status and group == "healthy":
            # a healthy volunteer's skin swab is healthy skin, whatever its lesion_site code (1947 writes 'HS';
            # 'HS' is read as healthy skin for a healthy volunteer only: it is also hidradenitis suppurativa)
            lesion_status = "healthy"
            healthy_skin[les or "(empty)"] += 1
        # local severity is a skin-lesion attribute: keep it only for skin / blister rows; a faecal or plasma
        # sample has no lesion, so its value (often a spurious 0 in the book) is dropped -> NaN downstream.
        local_sev = get("local_severity") if site in ("skin", "blister") else ""
        rows.append({
            "sample_id": ds, "raw_id": str(raw).strip(), "sample_name": get("sample_name"), "study": study,
            "subject": subject,
            "observation_unit": ou,                  # kept: it links a patient in two studies (datasets._link_persons)
            "site": site, "sample_source": get("sample_source"), "lesion_status": lesion_status,
            "lesion_number": lesion_nr,
            "timepoint": get("visit") or get("sampling_time") or get("occ") or get("occasion"),
            "group": group, "stage": stage,
            "global_severity": get("global_severity"), "local_severity": local_sev,
            "treatment": next((get(c) for c in META_ALIASES["treatment"] if get(c)), ""),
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
    if healthy_skin:
        codes = ", ".join(f"'{k}' ({v})" for k, v in healthy_skin.most_common())
        notes.append(f"[metadata] {p.name}: {sum(healthy_skin.values())} skin sample(s) of healthy volunteers read as "
                     f"healthy skin (lesion_site {codes})")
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


_VERSION = re.compile(r"(?:^|[_\-\s.])v(\d+)(?=$|[_\-\s.])", re.IGNORECASE)


def _version(name: str) -> int:
    """The version of a file name (`..._V2.xlsx` -> 2); 0 without one."""
    found = _VERSION.findall(Path(str(name)).stem)
    return max(int(x) for x in found) if found else 0


def _base_name(name: str) -> str:
    """The file name without extension and version token, lower case: the versions of one file share it."""
    return _VERSION.sub("", Path(str(name)).stem).lower().strip("_- .")


def newest_versions(paths) -> list:
    """Of the metadata files that differ only by version (same folder, same name otherwise), the newest; files
    without a version count as the oldest."""
    best = {}
    for p in paths:
        key = (str(Path(p).parent), _base_name(Path(p).name))
        if key not in best or _version(Path(p).name) > _version(Path(best[key]).name):
            best[key] = p
    keep = set(best.values())
    return [p for p in paths if p in keep]


def _name_features(name: str) -> dict:
    """Name tokens used to match a data file to its metadata file by name: study number, location
    (skin / gut / blister / plasma ..., modalities.location) and the other tokens (author, date ...). The version is
    not compared: only the newest version of a metadata file is a candidate (newest_versions)."""
    low = Path(str(name)).stem.lower()
    study = ""
    for n in SC.studies():
        if re.search(r"(?<!\d)" + n + r"(?!\d)", low):
            study = n
            break
    loc = R.location(low)                                 # from the modalities' location words
    toks = {t for t in re.findall(r"[a-z0-9]{2,}", _VERSION.sub(" ", low))
            if t not in {"xlsx", "xls", "xlsm", "rel", "abs"}}
    return {"study": study, "loc": loc, "toks": toks}


def _name_score(data_name: str, meta_name: str) -> float:
    d = _name_features(data_name)
    m = _name_features(meta_name)
    score = 0.0
    if d["study"] and d["study"] == m["study"]:
        score += 3.0
    if d["loc"] and d["loc"] == m["loc"]:
        score += 4.0
    score += len(d["toks"] & m["toks"]) * 1.0
    return score


def _modified(path) -> float:
    try:
        return os.path.getmtime(path)
    except OSError:
        return 0.0


SAME_COVERAGE = 0.9           # files holding at least 90% as many of a data file's ids as the best: copies of one


def match_metadata(chosen: list, studies: list, ids_of, values_of, whole_study: bool = True,
                   modified=_modified) -> tuple[list, pd.DataFrame, list]:
    """The metadata files to combine for the loaded data files `chosen`. Every data file of the studies loaded (also
    the files of other modalities that are not loaded) has ONE metadata file, chosen among the newest version of
    each file (`_V2` over `_V1`):
      1. a file that holds sample ids of the data file (ids_of / values_of) wins over one that holds none;
      2. of the files holding about as many of its ids as the best one (SAME_COVERAGE: copies or versions of one
         file, e.g. a corrected file saved under a new name), the most recently modified;
      3. then the most similar name (study number, skin / gut / blister / plasma, other words of the name);
      4. then the file of the data file's own study folder, then the most recently modified (a data file whose
         ids are unknown is matched on its name only).
    Those files of a study are combined, so that what one modality's metadata lacks (a stage, a skin type) comes
    from another's, matched on patient, site and timepoint. When more than one file holds a loaded data file's ids,
    a note says which is used and which are not (Data setup: To check).
    whole_study=False: the metadata files of `chosen` only (intake: the files of one new dataset).
    Returns ([(path, folder study)], table data file -> metadata file, notes)."""
    loaded_ids = {it.get("id") for it in chosen}
    loaded_studies = {it["study"] for it in chosen} if whole_study else set()
    same_study = [it for s in studies if s.study in loaded_studies for it in s.items
                  if it.get("id") not in loaded_ids and it.get("modality") != R.UNKNOWN]
    meta_paths = newest_versions([str(p) for s in studies for p in s.metadata])
    folder_study = {str(p): s.study for s in studies for p in s.metadata}
    all_meta = [(p, folder_study[p]) for p in meta_paths]
    used, rows, notes, rivals = {}, [], [], []
    for it in list(chosen) + same_study:
        loaded = it.get("id") in loaded_ids
        dname = it.get("file", "")
        ids = ids_of(it)
        held = {p: len(ids & values_of(p)) for p, _ in all_meta} if ids else {}
        top = max(held.values(), default=0)
        scored = []
        for p, st in all_meta:
            own = (st == it["study"])
            near = top > 0 and held.get(p, 0) >= SAME_COVERAGE * top
            date = modified(p)
            scored.append({"path": p, "study": st, "own": own, "holds": held.get(p, 0) > 0,
                           "copy_date": date if near else 0.0, "date": date,
                           "name": _name_score(dname, Path(p).name) + (1.0 if own else 0.0)})
        scored.sort(key=lambda x: (-int(x["holds"]), -x["copy_date"], -x["name"], -int(x["own"]), -x["date"]))
        best = scored[0] if scored else None
        if best is None:
            if loaded:
                notes.append(f"[metadata] {dname}: no metadata file found for it")
        else:
            used.setdefault(best["path"], best["study"])
        others = [x["path"] for x in scored[1:] if x["holds"]] if best is not None and best["holds"] else []
        if loaded and others:
            rivals.append((dname, best["path"], others))
        rows.append({"study": it["study"], "data file": dname, "loaded": "yes" if loaded else "",
                     "metadata file": Path(best["path"]).name if best else "none",
                     "sample ids found": f"{held.get(best['path'], 0)} of {len(ids)}"
                     if (ids and best) else ("-" if not ids else "0 of " + str(len(ids))),
                     "other files with its ids": ", ".join(Path(p).name for p in others)})
    for dname, chosen_path, others in rivals:
        combined = [Path(p).name for p in others if p in used]
        notes.append(f"[metadata] {dname}: {len(others) + 1} metadata files hold its sample ids; "
                     f"{Path(chosen_path).name} is used for it (the most recently modified of those holding most of "
                     f"its ids). Not used for it: {', '.join(Path(p).name for p in others)}"
                     + (f". Combined anyway for another data file, so a value missing in {Path(chosen_path).name} "
                        f"can come from {', '.join(combined)}; check that this is not an older copy"
                        if combined else ""))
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


def not_a_stage(stage: str, group: str = "") -> bool:
    """A value of a stage column that is a group label, not a stage: the row's own group, healthy, or a disease
    label of studies.toml that is not one of that disease's stages (e.g. 'MF' or 'mycosis fungoides'; 'FMF' and
    'Sezary' are stages)."""
    s = str(stage or "").strip().lower()
    if not s:
        return False
    if s == str(group or "").strip().lower() or s in ("healthy", "healthy volunteer", "hv", "control"):
        return True
    disease = SC.disease_of(s)
    return disease is not None and s not in SC.disease_stages(disease)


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
        if "stage" in df:                         # a group label written in the stage column is not a stage
            group = df["group"] if "group" in df else pd.Series("", index=df.index)
            wrong = [not_a_stage(s, g) for s, g in zip(df["stage"].map(_clean), group.map(_clean))]
            if any(wrong):
                df.loc[wrong, "stage"] = ""
                notes.append(f"[metadata] {Path(path).name}: {sum(wrong)} row(s) hold a group label, not a stage, "
                             "in the stage column: left empty there (the stage is taken from another file if any)")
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
            if c in TRACED:                       # which file(s) the value used comes from (Data setup's check)
                row[f"_from_{c}"] = ""
            if not vals:
                row[c] = ""
                continue
            distinct = []
            for v, _, _ in vals:
                if not any(_same(v, d) for d in distinct):
                    distinct.append(v)
            if len(distinct) == 1:
                row[c] = distinct[0]
                if c in TRACED:
                    row[f"_from_{c}"] = ", ".join(dict.fromkeys(f for _, f, _ in vals))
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
            if c in TRACED and used != "":
                row[f"_from_{c}"] = ", ".join(dict.fromkeys(f for v, f, o in vals if o and _same(v, used)))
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
    n_disc = int(disc["kind"].ne(LINK).sum())                # a patient id linked across files is a match
    notes.append(f"[metadata] combined {len(allrows)} rows of {len(frames)} file(s) into {len(combined)} samples"
                 + (f"; {n_multi} sample(s) are in more than one file" if n_multi else "")
                 + (f"; {n_disc} discrepancies (see the list on Data setup)" if n_disc else "; no discrepancies"))
    # A group of a disease the study does not have (studies.toml: diseases; e.g. MF on a 1806 row) is an
    # artifact: it becomes the patient's actual group (a row of the patient with an allowed group), else the study's
    # first disease.
    study_col = combined["study"].astype(str).str.strip()
    group_col = combined["group"].astype(str).str.strip()
    for study in sorted(study_col.unique()):
        allowed = SC.study_diseases(study)
        if not allowed:
            continue
        other = lambda g: SC.disease_of(g) is not None and SC.disease_of(g) not in allowed   # another known disease
        wrong = study_col.eq(study) & group_col.map(other)
        if not wrong.any():
            continue
        for subj in combined.loc[wrong, "subject"].unique():
            mine = study_col.eq(study) & combined["subject"].astype(str).eq(str(subj))
            others = combined.loc[mine & ~wrong & group_col.ne(""), "group"]
            fix = others.iloc[0] if len(others) else allowed[0]
            combined.loc[mine & wrong, "group"] = fix
            combined.loc[mine & wrong, "stage"] = ""
        notes.append(f"[metadata] {int(wrong.sum())} {study} row(s) had a group of a disease the study does not "
                     f"have ({', '.join(sorted(set(group_col[wrong])))}); set to the patient's actual group")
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
            flags.append({"kind": LINK, "study": study, "item": target, "field": "subject", "used": target,
                          "values": f"{other} ({files}); {target}", "files": files,
                          "rule": "the same patient number: the spelling of the clinical metadata is used"})
        allrows.loc[change[change].index, "subject"] = subj[change].map(linked)
        ex = next(iter(linked.items()))
        notes.append(f"[metadata] study {study}: {len(linked)} patient id(s) of other metadata files linked to the "
                     f"clinical metadata by number (e.g. '{ex[0]}' = '{ex[1]}')")
    return flags


LINK = "patient id"                                     # discrepancy kind of a patient id linked across files
TRACED = ("global_severity", "local_severity")           # values whose source file is kept (_from_<column>)


def _patient_level_flags(m: pd.DataFrame) -> list:
    """Values that should be one per patient (group) but differ between rows of the combined
    metadata. global_severity is NOT flagged: it legitimately varies per visit and per lesion, so a
    patient having different scores across visits is not a discrepancy."""
    out = []
    # a stage may change over the visits (it can rise, never fall): checked per visit after the timepoint mapping
    # (datasets._visit_stages), not here
    for field_, keys, rule in (
            ("group", ["study", "subject"], "one group per patient: skin rows first, 'healthy' wins"),):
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
