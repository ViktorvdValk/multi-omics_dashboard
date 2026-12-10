"""
ceramide_loader.py -- ceramide (lipidomics) tables: name parsing, Dataset construction and summary indices.

Accepted names (edit parse_ceramide if yours differ):
    NS_C34, NdS_C42, EOS_C68, AH_C44      class + carbon number
    CER[NP] C44, Cer NS C24:0
    Cer(d18:1/24:0), Cer(t18:0/24:0(2OH)) sphingoid base / fatty acid

Class = fatty acid code (N non-hydroxy, A alpha-hydroxy, EO esterified omega-hydroxy, O omega-hydroxy)
      + sphingoid base code (dS dihydrosphingosine, S sphingosine, P phytosphingosine, H 6-hydroxysphingosine,
        SD sphingadiene, T dihydroxy-dihydrosphingosine).

The carbon number is used exactly as written in the name; no rule decides whether it is a total or a
fatty-acid chain length. It must mean the same thing for every ceramide of a file.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

import datasets as DS
import modalities as R
import skin_engine as E

E_HEALTHY = E.HEALTHY_LABELS

FEATURE_ALIASES = ("ceramide", "ceramides", "lipid", "lipid_species", "species", "analyte", "compound",
                   "feature", "variable", "parameter")
BASES = {"dS": "dihydrosphingosine", "S": "sphingosine", "P": "phytosphingosine", "H": "6-hydroxysphingosine",
         "SD": "sphingadiene", "T": "dihydroxy-dihydrosphingosine"}
FATTY_ACIDS = {"N": "non-hydroxy", "A": "alpha-hydroxy", "EO": "esterified omega-hydroxy", "O": "omega-hydroxy"}
_CLASS = re.compile(r"^(EO|N|A|O)(DS|SD|S|P|H|T)$", flags=re.I)


def _canonical_class(code):
    m = _CLASS.match(code.strip())
    if not m:
        return None
    fa, base = m.group(1).upper(), m.group(2).upper()
    return fa, {"DS": "dS"}.get(base, base)


def parse_ceramide(name) -> dict:
    out = dict(cer_class="unknown", fa_code="", base_code="", fa_type="unknown", base_name="unknown",
               carbons=np.nan, unsaturations=np.nan)
    s = re.sub(r"^\s*(cer(amide)?s?)\b[\s_\-:]*", "", str(name).strip(), flags=re.I)
    m = re.search(r"([dtm])(\d{2}):(\d)\s*/\s*(\d{2}):(\d)(.*)", s, flags=re.I)          # d18:1/24:0
    if m:
        prefix, base_unsat = m.group(1).lower(), int(m.group(3))
        hydroxy = bool(re.search(r"oh|;o|h\d", m.group(6), flags=re.I)) or bool(re.search(r"/\s*[ah]", s))
        base = {"d": "S" if base_unsat == 1 else "dS" if base_unsat == 0 else "SD",
                "t": "P" if base_unsat == 0 else "H", "m": "S"}[prefix]
        fa = "A" if hydroxy else "N"
        out.update(carbons=float(m.group(4)), unsaturations=float(m.group(5)))
    else:
        m = re.search(r"\[?\(?\s*([A-Za-z]{2,4})\s*\]?\)?[\s_\-]*C?\s*(\d{2,3})(?::(\d))?", s)
        cls = _canonical_class(m.group(1)) if m else None
        if not cls:
            return out
        fa, base = cls
        out.update(carbons=float(m.group(2)), unsaturations=float(m.group(3)) if m.group(3) else np.nan)
    out.update(cer_class=fa + base, fa_code=fa, base_code=base, fa_type=FATTY_ACIDS[fa], base_name=BASES[base])
    return out


def feature_info(names) -> pd.DataFrame:
    return pd.DataFrame([parse_ceramide(n) for n in names], index=pd.Index(names, name="ceramide"))


def summary_indices(mat: pd.DataFrame, info: pd.DataFrame) -> pd.DataFrame:
    """Per-sample indices: total (ln), class fractions (%), EO fraction, and the abundance-weighted mean carbon
    number of the non-EO ceramides. A ceramide that was not detected contributes zero."""
    info = info.reindex(mat.columns)
    total = mat.sum(axis=1)
    total = total.where(total > 0)
    out = pd.DataFrame({"Total ceramides (ln)": np.log(total)}, index=mat.index)
    for cls in sorted(c for c in info["cer_class"].unique() if c != "unknown"):
        out[f"% {cls}"] = 100 * mat.loc[:, (info["cer_class"] == cls).values].sum(axis=1) / total
    eo = (info["fa_code"] == "EO").values
    if eo.any():
        out["% EO classes"] = 100 * mat.loc[:, eo].sum(axis=1) / total
    sel = (~eo) & info["carbons"].notna().values
    if sel.sum() >= 2:
        sub, c = mat.loc[:, sel], info.loc[sel, "carbons"].values
        denom = sub.sum(axis=1)
        out["Mean carbon number, non-EO"] = (sub * c).sum(axis=1) / denom.where(denom > 0)
    return out


def _norm(x) -> str:
    return re.sub(r"[\s\-]+", "_", str(x).strip().lower())


# first-column labels of a ceramide x sample table that are not ceramides (a 'subject' row and the like)
LABEL_ROWS = ({a for v in DS.COLUMN_ALIASES.values() for a in v} | set(DS.METADATA_COLUMNS) | set(DS.ID_COLUMNS)
              | {"patient_nr", "subject_nr", "visit_nr", "sample_name"})


def by_sample(df: pd.DataFrame) -> bool:
    """True for a ceramide x sample table: the first column holds the ceramide names (at least three read as
    ceramides), every other column is one sample, and there is no subject or value column."""
    cols = {_norm(c) for c in df.columns}
    if cols & (set(DS.COLUMN_ALIASES["subject"]) | set(DS.COLUMN_ALIASES["value"])) or df.shape[1] < 2:
        return False
    first = df.iloc[:, 0].astype(str)
    return sum(parse_ceramide(v)["cer_class"] != "unknown" for v in first) >= 3


def samples_from_metadata(df: pd.DataFrame, study: str, meta_df, label: str = "") -> tuple[pd.DataFrame, list]:
    """A ceramide x sample table as one row per sample (sample_id, study, subject, timepoint, site + one column per
    ceramide). Subject, visit and lesion status come from the metadata file, matched by sample id (the column name
    against the metadata's sample identifier, else its sample name); a subject row in the table is not used. Samples without a metadata
    row, or without a subject there, are left out with a note."""
    name = f"[ceramides] {label}: " if label else "[ceramides] "
    if meta_df is None or len(meta_df) == 0:
        raise ValueError(f"{name}the table has one column per sample and no subject column; its samples are matched "
                         f"to the metadata file by sample id, but no metadata file was read")
    notes = []
    first = df.iloc[:, 0].astype(str).str.strip()
    is_label = first.map(lambda v: _norm(v) in LABEL_ROWS) | first.eq("") | first.str.lower().isin(["nan", "none"])
    labels = sorted(set(first[is_label & first.ne("")]) - {"nan", "None"})
    if labels:
        notes.append(f"{name}row(s) not read as ceramides: {labels} (subject, visit and site come from the "
                     f"metadata file, by sample id)")
    feats = df[~is_label.values]
    samples = [c for c in df.columns[1:] if str(c).strip() and not str(c).lower().startswith("unnamed")]
    mat = feats.set_index(feats.columns[0])[samples].T                    # samples x ceramides
    m = meta_df[meta_df["study"].astype(str).map(DS.norm_study).eq(DS.norm_study(study))] if study else meta_df
    key = lambda v: str(v).strip().upper()
    loose = lambda v: re.sub(r"[^A-Z0-9]", "", key(v))          # 'S01-d14' and 'S01_D14' are one id
    lookup, lookup_loose = {}, {}
    for col in ("raw_id", "sample_id", "sample_name"):      # NGID: sample identifier, bridged id, sample name
        if col in m:
            for idx, v in m[col].items():
                if key(v) and key(v) not in ("NAN", "NONE"):
                    lookup.setdefault(key(v), idx)
                    lookup_loose.setdefault(loose(v), set()).add(idx)
    rows, missing, no_subject, no_site = [], [], [], []
    for s in mat.index:
        hits = lookup_loose.get(loose(s), set()) if loose(s) else set()
        i = lookup.get(key(s), next(iter(hits)) if len(hits) == 1 else None)   # a loose match only if unique
        if i is None:
            missing.append(str(s))
            continue
        r = m.loc[i]
        get = lambda c: "" if c not in r or pd.isna(r[c]) else str(r[c]).strip()
        subject = get("subject")
        if not subject:
            no_subject.append(str(s))
            continue
        status = get("lesion_status").lower()
        if not status and get("group").lower() in E_HEALTHY:
            status = "healthy"                       # a healthy volunteer's skin is healthy skin
        if not status:
            no_site.append(str(s))
            continue
        if status == "lesional" and get("lesion_number") not in ("", "1"):
            status = f"l{get('lesion_number')}"      # lesion 2 of the visit (tidy_table: a second lesion)
        rows.append({"_col": s, "sample_id": get("sample_id") or str(s).strip().upper(), "study": DS.norm_study(study),
                     "subject": subject, "timepoint": get("timepoint"), "site": status})
    for what, ids in (("are not in the metadata file", missing), ("have no subject in the metadata file", no_subject),
                      ("have no lesion status in the metadata file", no_site)):
        if ids:
            notes.append(f"{name}{len(ids)} sample(s) {what} and are left out, e.g. {ids[:3]}")
    if not rows:
        raise ValueError(f"{name}none of the {len(mat)} sample columns was found in the metadata file (by sample id)")
    info = pd.DataFrame(rows)
    out = pd.concat([info.drop(columns="_col").reset_index(drop=True),
                     mat.loc[info["_col"]].reset_index(drop=True)], axis=1)
    return out, notes


def ceramide_dataset(raw, meta_df=None) -> DS.Dataset:
    """raw: one table, or a list of (table, study of its folder, file name) -- several files are combined; a
    table without a study column gets the study of its folder. A ceramide x sample table (ceramides as rows, one
    column per sample) takes its samples' subject, visit and site from meta_df (the combined metadata), matched by
    sample id."""
    tables = raw if isinstance(raw, list) else [(raw, None, "")]
    parts, notes = [], []
    for df, study, label in tables:
        if by_sample(df):
            df, n = samples_from_metadata(df, study, meta_df, label)
            notes += n
        t, n = DS.tidy_table(df, FEATURE_ALIASES, "ceramides", default_study=study)
        parts.append(t)
        notes += [x.replace("[ceramides]", f"[ceramides] {label}:") if label and len(tables) > 1 else x for x in n]
    tidy = pd.concat(parts, ignore_index=True, sort=False)
    ds = DS.abundance_dataset("ceramides", R.label("ceramides"), tidy, notes, "ceramide")
    ds.feature_info = feature_info(ds.mat.columns)
    unknown = int((ds.feature_info["cer_class"] == "unknown").sum())
    if unknown:
        ex = ds.feature_info.index[ds.feature_info["cer_class"] == "unknown"][:5].tolist()
        ds.notes.append(f"[ceramides] {unknown} name(s) could not be read as class + carbon number (e.g. {ex}); they "
                        f"are analysed as single ceramides but left out of the class and carbon-number indices")
    ds.derived = summary_indices(ds.mat, ds.feature_info)
    return ds


def ceramide_summary(ds: DS.Dataset) -> pd.DataFrame:
    info = ds.feature_info
    det = ds.mat.gt(0)
    return (pd.DataFrame({"class": info["cer_class"], "carbon number": info["carbons"],
                          "measured above zero in": det.mean(), "median (when measured)": ds.mat.where(det).median(),
                          "mean share of total (%)": 100 * ds.mat.div(ds.mat.sum(axis=1), axis=0).mean()})
            .rename_axis("ceramide").reset_index())
