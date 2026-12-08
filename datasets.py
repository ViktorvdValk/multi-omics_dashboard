"""
datasets.py -- one data model for every modality (skin, gut, ceramides, energy metabolism).

A Dataset holds, with identical row index (one row per measured sample):
    mat     raw scale       relative abundance (compositional) or concentration (abundance; 0 = not detected)
    values  analysis scale  CLR per compartment (compositional) or ln(concentration) (abundance)
    md      the engine's standard metadata: study, sample, patient, site, group, severity,
            skin_type, timepoint, pasi, body_site
    derived optional per-sample summary indices (alpha diversity, ceramide class fractions, ratios)

Metadata (group, severity, PASI, global / local severity, skin type, body site) comes from the metadata file
only; see "the metadata file" below for how samples are matched to its rows.

How samples of different modalities are matched: study + patient + timepoint.
    patient    "<study>|<subject>". Ids are trimmed and '12.0' / '012' become '12'. If a table writes the
               subject differently from the metadata file (e.g. '902_XY' vs '902'), match_subjects()
               finds the rule that matches most patients and reports it.
    timepoint  every dataset keeps its own raw label; timepoint_map() proposes a canonical visit
               (baseline / mid / mid2 / follow-up / follow-up2) per dataset, study and raw label, editable in
               Data setup.
    site       lesional / non-lesional / nostril / gut / blister / plasma ... is never averaged.

Zeros and missing values (concentration tables): a zero is read as "below the detection limit", not as a
real concentration of zero. By default such values are left out (NaN on the ln scale); set_imputation()
can fill them instead.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import os

import numpy as np
import pandas as pd

import modalities as R
import skin_engine as E
import study_config as SC

MD_COLS = ["study", "sample", "patient", "site", "group", "severity", "skin_type", "timepoint", "pasi", "body_site",
           "lesion_rank", "lesion", "local_severity", "global_severity", "healthy_match", "person", "treatment"]
# person: the patient, or for a patient who is in two studies one id for both study patients ('1947|13 = 2230|22');
# permutation tests that pool studies move a person's samples together (see harmonise and skin_engine.make_permuter)
# location codes of a patient's second, less severe lesion in the concentration tables (first lesion: l1 / x1 / tl)
SECOND_LESION_CODES = {"x2", "le2", "l2", "lesional-2", "lesional2"}
SKIN_SITES = ("non-lesional", "lesional", "healthy", "nostril")
CANONICAL_TIMEPOINTS = list(E.TIMEPOINT_ORDER)            # screening, baseline, mid, mid2, follow-up
# Authoritative study-specific timepoint label -> canonical visit mapping (overrides the auto-guess): the
# 'timepoints' of every study in studies.toml (the file's own codes). See docs/study_design.md ("Timepoints").
TIMEPOINT_OVERRIDES = SC.timepoint_overrides()


def _override_timepoint(study, label) -> str | None:
    return SC.timepoint_overrides().get((str(study), str(label).strip()))


NO_LABEL = "(none)"
NOT_APPLICABLE = {"nvt", "nvt.", "n.v.t.", "na", "n/a", "n.a.", "-", "none", "nan", ""}
IMPUTATIONS = {
    "none": "leave out (no imputation)",
    "half-min": "half of the smallest measured value (below detection limit)",
    "knn": "k-nearest neighbours (value missing by chance)",
}

# column aliases of the concentration tables (lower-case, spaces -> '_'). First match wins.
COLUMN_ALIASES = {
    "study": ["study", "study_id", "studynr", "protocol"],
    "subject": ["subject", "subj_id", "subject_id", "subjid", "patient", "patient_id", "participant", "subj"],
    "timepoint": ["timepoint", "sampling_time", "occ", "occasion", "visit", "time", "day", "week", "timepoint_code"],
    "site": ["location", "lesion_status", "lesion", "site", "matrix", "compartment", "specimen", "site_code", "lesion_site",
             "sample_source"],
    "batch": ["batch", "plate", "run"],
    "value": ["value", "concentration", "conc", "amount", "result", "intensity", "area", "relative_abundance"],
    "_ignore": ["lcab_id", "sample_id", "sample", "sample_nr", "id", "nr"],
}
# Metadata columns a concentration table may also have. They are NOT used: group, severity, PASI, global and local
# severity, skin type and body site come from the metadata file only (see "the metadata file" below).
METADATA_COLUMNS = ["stage", "severity", "group", "diagnosis", "disease", "cohort", "population", "pasi",
                    "global_severity", "local_severity", "lesion_rank", "region", "skin_type", "region_location",
                    "body_site"]
# columns that can hold a sample id, to match a table's samples to the metadata file's sample_id (first found wins)
ID_COLUMNS = ["sample_id", "lcab_id", "sample", "sample_nr", "id", "nr"]


@dataclass
class Dataset:
    name: str                       # the view key of its modality (modalities/): 'skin', 'gut', 'energy' ...
    label: str
    kind: str                       # 'compositional' | 'abundance'
    mat: pd.DataFrame
    values: pd.DataFrame
    md: pd.DataFrame
    feature_label: str = "feature"
    pseudo: float | None = None
    derived: pd.DataFrame | None = None
    feature_info: pd.DataFrame | None = None
    notes: list = field(default_factory=list)
    raw_timepoint: pd.Series | None = None      # the file's own timepoint label per sample
    site_titles: dict = field(default_factory=dict)   # display name per site (e.g. lesional -> blister lesional)
    patient_site: dict = field(default_factory=dict)  # site of a PATIENT's sample at a healthy-reference site
    healthy_sites: tuple = ()                          # sites whose healthy samples become site 'healthy' 
    log_observed: pd.DataFrame | None = None    # abundance: ln(concentration), NaN where zero / missing
    imputation: str = "none"
    ratio_defs: list = field(default_factory=list)
    sample_ids: pd.Series | None = None         # the table's own sample id (sample_id / LCAB_ID ...) per sample
    metadata_match: pd.DataFrame | None = None  # how every sample was matched to the metadata file

    @property
    def sites(self):
        present = list(pd.unique(self.md["site"]))
        return [s for s in E.SITES if s in present] + sorted(s for s in present if s not in E.SITES)

    def site_title(self, site) -> str:
        return self.site_titles.get(site, site)

    def set_imputation(self, method: str):
        """Abundance data only: how zero / missing values enter the analysis ('none' leaves them out)."""
        if self.kind != "abundance" or method == self.imputation:
            return
        self.values = impute(self.log_observed, self.md, method)
        self.imputation = method


# =============================================================== keys and numbers
def norm_subject(value) -> str:
    s = re.sub(r"\.0+$", "", str(value).strip())           # 12.0 (Excel) -> 12
    if s.isdigit():
        s = s.lstrip("0") or "0"                            # 012 -> 12
    return s.upper()


def norm_study(value) -> str:
    m = re.search(r"(\d{4})", str(value))                   # 'CHDR1806' -> '1806'
    return m.group(1) if m else str(value).strip()


def norm_timepoint(series: pd.Series) -> pd.Series:
    t = series.astype("string").str.strip().str.lower().str.replace(r"\.0+$", "", regex=True)
    return t.replace({"": pd.NA, "nan": pd.NA, "none": pd.NA, "<na>": pd.NA})


def _text(series: pd.Series) -> pd.Series:
    """Plain Python strings, '' for missing (pandas string columns keep NaN through astype(str))."""
    return series.astype(object).map(lambda v: "" if pd.isna(v) else str(v).strip())


def to_number(series: pd.Series) -> pd.Series:
    """Numbers written with a decimal comma or a decimal point ('1,100' -> 1.1; '1.234,5' -> 1234.5)."""
    def fix(v):
        v = re.sub(r"\s", "", v)
        if "," in v and "." in v:
            return v.replace(".", "").replace(",", ".") if v.rfind(",") > v.rfind(".") else v.replace(",", "")
        return v.replace(",", ".")
    return pd.to_numeric(_text(series).map(fix), errors="coerce")


# =============================================================== microbiome
def microbiome_datasets(mat: pd.DataFrame, md: pd.DataFrame, notes=()) -> dict:
    """Split the load_studies() output into a skin (incl. nostril) and a gut Dataset."""
    md = md.copy()
    parts = md["patient"].astype(str).str.split("|", n=1, expand=True)
    md["patient"] = parts[0].map(norm_study) + "|" + parts[1].map(norm_subject)
    md["person"] = md["patient"]                             # linked across studies in harmonise
    md["treatment"] = ""                                     # from the metadata file (apply_patient_metadata)
    raw_tp = norm_timepoint(md["timepoint"])
    pseudo = float(mat.values[mat.values > 0].min() / 2)
    clr_all = E.clr_by_compartment(mat, md, pseudo)          # once, on everything: independent of filters
    out = {}
    for name, mask in (("skin", md["site"].isin(SKIN_SITES)), ("gut", md["site"].eq("gut"))):
        label = R.label(name)
        idx = md.index[mask.values]
        if len(idx) == 0:
            continue
        sub = mat.loc[idx]
        keep = sub.columns[(sub > 0).any(axis=0)]
        derived = pd.DataFrame({"Shannon": E.shannon(sub), "Observed taxa": (sub > 0).sum(axis=1).astype(float)})
        out[name] = Dataset(name, label, "compositional", sub[keep], clr_all.loc[idx, keep], md.loc[idx, MD_COLS].copy(),
                            feature_label="taxon", pseudo=pseudo, derived=derived,
                            notes=list(notes) if name == "skin" else [], raw_timepoint=raw_tp.loc[idx])
    return out


# =============================================================== concentration tables
def tidy_table(raw: pd.DataFrame, feature_aliases, name: str, default_study=None, default_site=None,
               feature_filter=None):
    """Standardise a long or wide concentration table. Returns (tidy long DataFrame, notes).
    tidy columns: study, subject, timepoint, site, feature, value (+ group, severity, pasi ... when present).
    feature_filter: optional function feature-name -> True if it may be a feature (energy metabolism:
    only the metabolites of energy_loader.METABOLITES). Default None keeps every numeric column, as before."""
    notes = []
    df = raw.copy()
    df.columns = [re.sub(r"[\s\-]+", "_", str(c).strip().lower()) for c in df.columns]
    original = dict(zip(df.columns, [str(c).strip() for c in raw.columns]))
    ren = {}
    for target, aliases in {**COLUMN_ALIASES, "feature": list(feature_aliases)}.items():
        for a in aliases:
            if a in df.columns and a not in ren and (target == "_ignore" or target not in ren.values()):
                ren[a] = target if target != "_ignore" else f"_ignore_{a}"
                if target != "_ignore":
                    break
    for c in METADATA_COLUMNS:
        if c in df.columns and c not in ren:
            ren[c] = f"_meta_{c}"
    df = df.rename(columns=ren)
    skipped = [original.get(c, c) for c, t in ren.items() if t.startswith("_meta_")]
    if skipped:
        notes.append(f"[{name}] metadata column(s) in this table are not used (metadata comes from the metadata file "
                     f"only): {skipped}")
    if "subject" not in df:
        raise ValueError(f"[{name}] no subject column found. Columns: {list(raw.columns)}")
    if "value" not in df or "feature" not in df:               # wide table -> long
        ids = [c for c in df.columns if c in COLUMN_ALIASES or c.startswith(("_ignore_", "_meta_"))]
        numeric = [c for c in df.columns if c not in ids and to_number(df[c]).notna().any()]
        if feature_filter is not None:
            feats = [c for c in numeric if feature_filter(original.get(c, c))]
            skipped = [original.get(c, c) for c in numeric if not feature_filter(original.get(c, c))]
            if skipped:
                notes.append(f"[{name}] column(s) not used as features (feature_filter): {skipped}")
        else:
            feats = numeric
        if not feats:
            raise ValueError(f"[{name}] need a long table (feature + value columns) or a wide table with "
                             f"numeric feature columns. Columns: {list(raw.columns)}")
        df = df.melt(id_vars=ids, value_vars=feats, var_name="feature", value_name="value")
        df["feature"] = df["feature"].map(lambda c: original.get(c, c))
    elif feature_filter is not None:                            # long table: drop features that fail the filter
        kept = df["feature"].map(feature_filter)
        dropped = sorted(set(_text(df.loc[~kept, "feature"])))
        if dropped:
            notes.append(f"[{name}] row(s) of feature(s) not used as features (feature_filter): {dropped}")
            df = df.loc[kept]
    text = _text(df["value"])
    df["value"] = to_number(df["value"])
    odd = df["value"].isna() & ~text.str.lower().isin({"", "nan", "none", "<na>"})
    if odd.any():
        notes.append(f"[{name}] {int(odd.sum())} value(s) are not numbers (e.g. {sorted(set(text[odd]))[:4]}) and "
                     f"count as missing")
    df["feature"] = _text(df["feature"])
    if "study" not in df:
        if default_study is None:
            raise ValueError(f"[{name}] no study column found and no default study given")
        df["study"] = default_study
    df["study"] = df["study"].map(norm_study)
    df["subject"] = df["subject"].map(norm_subject)
    df["timepoint"] = norm_timepoint(df["timepoint"]) if "timepoint" in df else pd.NA
    id_col = next((f"_ignore_{c}" for c in ID_COLUMNS if f"_ignore_{c}" in df), None)
    df["_sample_id"] = _text(df[id_col]) if id_col else ""
    if "site" in df:
        raw_site = _text(df["site"]).str.lower().str.replace(r"[ _]", "-", regex=True)
        healthy = raw_site.isin(E.HEALTHY_LABELS)
        site = raw_site.replace({c: "lesional" for c in SECOND_LESION_CODES}).replace(E.SITE_ALIASES)
        site = site.replace({"rnos": "nostril", "nan": default_site or name, "": default_site or name})
        df["site"] = site.mask(healthy, "healthy")
        df["_healthy_site"] = healthy
        # two lesions of one patient are written as two location codes (e.g. X1 and X2): keep them apart
        df["_second_lesion"] = raw_site.isin(SECOND_LESION_CODES)
        if "lesion" not in df:
            df["lesion"] = np.where(df["_second_lesion"], "second lesion (" + raw_site.str.upper() + ")", "")
    else:
        df["site"] = default_site or name
        df["_healthy_site"] = False
    return df, notes


def abundance_dataset(name, label, tidy, notes, feature_label) -> Dataset:
    """Build a Dataset from a tidy long concentration table (see tidy_table)."""
    notes = list(notes)
    tidy = tidy.copy()
    tidy["patient"] = tidy["study"] + "|" + tidy["subject"]
    tp = tidy["timepoint"].astype(object).where(tidy["timepoint"].notna(), "")
    if "lesion" in tidy.columns:
        les = tidy["lesion"].astype(object).where(tidy["lesion"].notna(), "").astype(str)
    else:
        les = pd.Series("", index=tidy.index)
    tidy["uid"] = tidy["patient"] + "|" + tidy["site"].astype(str) + "|" + tp.astype(str) + "|" + les
    dup = int(tidy.dropna(subset=["value"]).duplicated(["uid", "feature"]).sum())
    if dup:
        notes.append(f"[{name}] {dup} repeated measurement(s) of the same sample and {feature_label} were averaged")
    mat = tidy.pivot_table(index="uid", columns="feature", values="value", aggfunc="mean")
    n_zero, n_blank, n_neg = int(mat.eq(0).values.sum()), int(mat.isna().values.sum()), int(mat.lt(0).values.sum())
    observed = mat.gt(0)
    keep = observed.any(axis=0)
    if (~keep).any():
        notes.append(f"[{name}] dropped {int((~keep).sum())} {feature_label}(s) without any value above zero")
    mat, observed = mat.loc[:, keep], observed.loc[:, keep]
    if n_zero or n_blank or n_neg:
        notes.append(f"[{name}] {n_zero} zero, {n_blank} missing and {n_neg} negative value(s) "
                     f"({(n_zero + n_blank + n_neg) / max(observed.size, 1):.1%} of all values) are left out of the "
                     f"analysis of that {feature_label} unless imputation is switched on")
    log_obs = np.log(mat.where(observed))

    first = tidy.drop_duplicates("uid").set_index("uid").loc[mat.index]
    md = pd.DataFrame(index=mat.index)
    md["study"] = first["study"].values
    md["sample"] = [u.split("|", 1)[1] for u in mat.index]
    md["patient"] = first["patient"].values
    md["site"] = first["site"].astype(str).values
    # group, severity, PASI, skin type, body site and the severity scores come from the metadata file only
    # (filled by harmonise / apply_timepoint_map); a healthy-volunteer site label only sets the site
    for c in ("group", "severity", "skin_type", "body_site"):
        md[c] = pd.array([np.nan] * len(md), dtype=object)
    md["timepoint"] = pd.array(first["timepoint"].values, dtype="string")
    for c in ("pasi", "local_severity", "global_severity"):
        md[c] = np.nan
    md["lesion"] = pd.array(first["lesion"].values, dtype="string") if "lesion" in first else pd.array([""] * len(first), dtype="string")
    md["healthy_match"] = ""
    md["person"] = md["patient"]                             # linked across studies in harmonise
    md["treatment"] = ""                                     # from the metadata file (apply_patient_metadata)
    second = (first["_second_lesion"].eq(True).values if "_second_lesion" in first
              else np.zeros(len(first), bool))
    md["lesion_rank"] = np.where(md["site"].eq("lesional"), np.where(second, 2.0, 1.0), np.nan)
    md["lesion_rank"] = rank_lesions(md)
    n_multi = int((md["lesion_rank"] > 1).sum())
    if n_multi:
        notes.append(f"[{name}] {md.loc[md['lesion_rank'] > 1, 'patient'].nunique()} patient(s) have more than one "
                     f"lesional sample at a timepoint (lesion codes); lesion 1 is matched to the most severe lesion "
                     f"of the metadata file and lesion 2 to the less severe one")
    ids = first["_sample_id"] if "_sample_id" in first else pd.Series("", index=first.index)
    return Dataset(name, label, "abundance", mat.where(observed, 0.0), log_obs.copy(), md[MD_COLS],
                   feature_label=feature_label, notes=notes, raw_timepoint=md["timepoint"].copy(),
                   log_observed=log_obs, sample_ids=pd.Series(_text(ids).values, index=md.index))


def rank_lesions(md: pd.DataFrame) -> pd.Series:
    """lesion_rank (1 = most severe) of the lesional samples within patient and timepoint: by local severity
    (highest first) when the lesions have one; equal values, or none, by the rank already given (the lesion
    number: L1 before L2). NaN for other sites."""
    import load_studies as L
    rank = pd.to_numeric(md["lesion_rank"], errors="coerce").copy()
    les = md["site"].eq("lesional")
    if not les.any():
        return rank
    tp = md["timepoint"].astype(object).where(md["timepoint"].notna(), "").astype(str)
    sev = pd.to_numeric(md["local_severity"], errors="coerce")
    for _, idx in md[les].groupby([md.loc[les, "patient"].astype(str).to_numpy(dtype=object), tp[les].to_numpy(dtype=object)]).groups.items():
        if len(idx) < 2:
            rank.loc[idx] = 1.0
        elif sev.loc[idx].notna().all() and sev.loc[idx].nunique() > 1:
            rank.loc[idx] = L.severity_rank(sev.loc[idx], rank.loc[idx])
        else:
            rank.loc[idx] = rank.loc[idx].fillna(1.0).rank(method="min")
    return rank


# =============================================================== imputation (optional)
def nan_euclidean(Z: np.ndarray) -> np.ndarray:
    """Euclidean distance using the coordinates both rows have, scaled up to the full number of coordinates."""
    ok = ~np.isnan(Z)
    X = np.where(ok, Z, 0.0)
    sq = (X ** 2) @ ok.T + ok @ (X ** 2).T - 2 * X @ X.T
    n = ok.astype(float) @ ok.T
    with np.errstate(invalid="ignore", divide="ignore"):
        D = np.sqrt(np.clip(sq, 0, None) * Z.shape[1] / n)
    D[n == 0] = np.nan
    np.fill_diagonal(D, 0.0)
    return D


def impute(log_obs: pd.DataFrame, md: pd.DataFrame, method: str, k: int = 5) -> pd.DataFrame:
    """none: unchanged. half-min: ln(smallest measured value / 2) per feature, for values below the detection
    limit. knn: mean of the k most similar samples of the same site (z-scored ln scale), for values missing
    by chance; it is not suited to values that are missing because they are low."""
    if method == "none":
        return log_obs.copy()
    if method == "half-min":
        return log_obs.fillna(log_obs.min() - np.log(2))
    if method != "knn":
        raise ValueError(method)
    out = log_obs.copy()
    for site in pd.unique(md["site"]):
        rows = md.index[md["site"] == site]
        X = log_obs.loc[rows]
        mu, sd = X.mean(), X.std(ddof=0).replace(0, 1).fillna(1)
        Z = ((X - mu) / sd).values
        D = nan_euclidean(Z)
        np.fill_diagonal(D, np.inf)
        D = np.where(np.isnan(D), np.inf, D)
        filled = Z.copy()
        for i, j in zip(*np.where(np.isnan(Z))):
            cand = np.where(~np.isnan(Z[:, j]) & np.isfinite(D[i]))[0]
            near = cand[np.argsort(D[i, cand])[:k]]
            filled[i, j] = Z[near, j].mean() if len(near) else 0.0
        out.loc[rows] = filled * sd.values + mu.values
    return out.fillna(log_obs.mean())



# =============================================================== the metadata file
# The metadata file (meta_data_all_complete.csv) is the ONLY source of sample metadata: group, severity (stage),
# PASI, global severity, local severity, skin type and body site. Data files only identify their samples (sample
# id, or study + subject + site + timepoint + lesion code). A sample is matched to a metadata row
#   1. by sample id: the table's sample id (microbiome: sample_id; concentration tables: sample_id / LCAB_ID ...)
#      equals the metadata sample_id, or else
#   2. by study + patient + site + timepoint (+ lesion number for a patient with several lesions at a visit).
# Patient-level fields (group, severity, PASI) need only the patient; the global severity needs the visit
# (study + patient + timepoint); local severity, skin type and body site need the matched row.
METADATA_LABEL = "Metadata file"
MICROBIOME_LABELS = ("Skin microbiome", "Gut microbiome")


@dataclass
class MetadataReference:
    path: str
    rows: pd.DataFrame                  # one row per metadata row (standardised, see load_metadata_reference)
    patients: pd.DataFrame              # index 'study|subject': group, severity, pasi
    notes: list = field(default_factory=list)
    label: str = METADATA_LABEL
    persons: dict = field(default_factory=dict)  # 'study|subject' -> person, for patients who are in two studies

    @property
    def subjects(self) -> dict:
        out = {}
        for p in self.patients.index:
            study, subj = p.split("|", 1)
            out.setdefault(study, set()).add(subj)
        return out


def read_metadata_file(path) -> pd.DataFrame:
    """The metadata file as text, lower-case column names (csv like load_studies, or Excel).
    Accepts a path, or a DataFrame / pandas read directly (so the combined frame can be passed
    in memory without a file on disk)."""
    if isinstance(path, pd.DataFrame):
        m = path.copy()
    else:
        p = str(path)
        m = pd.read_excel(p, dtype=str) if p.lower().endswith((".xlsx", ".xls")) else pd.read_csv(p, dtype=str)
    m.columns = [str(c).strip().lower() for c in m.columns]
    return m


def load_metadata_reference(path, pasi_cutoffs=(10, 20)) -> MetadataReference:
    """Standardise every row of the metadata file (all studies and sites), with the same rules as the microbiome
    loader: one group per subject (skin rows first, 'healthy' wins), stage per patient, PASI = the highest global
    severity of a psoriasis patient (severity mild / moderate / severe from it when there is no stage), the lesion
    number from local_severity (1 = most severe lesion of the visit)."""
    import load_studies as L                       # same lesion and score rules as the microbiome loader
    m = read_metadata_file(path)
    missing = {"study", "subject"} - set(m.columns)
    if missing:
        raise ValueError(f"metadata file {path} has no column(s) {sorted(missing)}")
    notes = []
    get = lambda c: m[c] if c in m else pd.Series(np.nan, index=m.index, dtype=object)
    sample = _text(get("sample_id"))
    study = _text(m["study"]).map(lambda v: norm_study(v) if v else "")
    subj_raw = _text(m["subject"])
    subj_raw = subj_raw.where(subj_raw.ne(""), sample)
    keep = study.ne("") & subj_raw.ne("")
    if (~keep).any():
        notes.append(f"[metadata] {int((~keep).sum())} row(s) without study or subject are not used")
    m, sample, study, subj_raw = m[keep].copy(), sample[keep], study[keep], subj_raw[keep]
    subject = pd.Series([own_subject(norm_subject(s), st) for s, st in zip(subj_raw, study)], index=subj_raw.index)
    patient = study + "|" + subject
    persons, person_notes = _link_persons(m, study, patient)
    notes += person_notes

    compartment = _text(m["site"]).str.lower() if "site" in m else pd.Series("", index=m.index)
    status = _text(get("lesion_status")).str.lower().str.replace(r"[ _]", "-", regex=True)
    status = status.replace({"rnos": "nostril", "nonlesional": "non-lesional", "non-lesion": "non-lesional"})
    status = status.replace(E.SITE_ALIASES)
    if "sample_source" in m:          # e.g. energy metadata: 'blister perilesional' / 'blister non-lesional' / 'plasma'
        # kept apart from the skin sites ('blister-lesional', 'blister-non-lesional', 'blister', 'plasma'): a blister
        # is never a second skin lesion of the visit, and skin samples are never matched to a blister row
        src = _text(m["sample_source"]).str.lower().str.replace(r"[ _]", "-", regex=True)
        kind = pd.Series(np.where(src.str.contains("plasma|serum"), "plasma",
                                  np.where(src.str.contains("blister"), "blister", "")), index=m.index)
        sub = src.str.replace("blister", "", regex=False).str.strip("-").replace(E.SITE_ALIASES)
        label = kind + np.where(kind.eq("blister") & sub.isin(["lesional", "non-lesional"]), "-" + sub, "")
        status = status.where(status.ne("") | kind.eq(""), label)
    site = status.where(status.ne(""), compartment).mask(compartment.eq("gut"), "gut")
    site = site.mask(site.isin(E.HEALTHY_LABELS), "healthy")
    raw_tp = norm_timepoint(get("timepoint"))
    rows_for_rank = m.assign(timepoint=raw_tp.astype(object).where(raw_tp.notna(), "").astype(str),
                             lesion_number=L.lesion_numbers(m, _text(get("lesion_status"))))   # L1 / X2 / ...
    site, lesion_rank, _, rank_notes = L.rank_lesions(rows_for_rank, patient, site.astype(object), "metadata")
    notes += [n.replace("load_studies.py", "load_studies.py (metadata file)") for n in rank_notes]

    # patient level: group (one per subject; skin rows first, 'healthy' wins), severity, PASI
    def one_group(vals):
        vals = [v for v in vals if v and v.lower() != "nan"]
        if not vals:
            return np.nan
        if any(v.lower() in E.HEALTHY_LABELS for v in vals):
            return E.HEALTHY
        return vals[0]
    by_patient = pd.DataFrame({"patient": patient, "group": _text(get("group")),
                               "treatment": _text(get("treatment")),
                               "skin_first": compartment.ne("skin").astype(int),
                               "stage": _text(get("stage")).str.lower().replace({"none": "", "unknown": "", "nan": ""})})
    by_patient = by_patient.sort_values("skin_first", kind="stable").groupby("patient")
    group = by_patient["group"].agg(lambda g: one_group(g.tolist()))
    stages = by_patient["stage"].agg(lambda g: sorted({v for v in g if v}))
    # the patient's study treatment(s): every distinct value in the file, in order ('a; b' after a switch)
    treatment = by_patient["treatment"].agg(lambda g: "; ".join(dict.fromkeys(v for v in g if v)))
    several = stages[stages.map(len) > 1]
    if len(several):
        notes.append(f"[metadata] {len(several)} patient(s) have more than one stage: every sample gets the stage "
                     f"of its own visit (a stage can rise, never fall; see the notes on stages per visit)")
    # patient level (overview, samples without a timepoint): the first stage in the file; per visit in
    # apply_sample_metadata
    severity = by_patient["stage"].agg(lambda g: next((v for v in g if v), np.nan)).astype(object)
    global_score = to_number(get("global_severity"))
    is_psoriasis = group.astype(str).str.lower().eq("psoriasis")
    pasi = global_score.groupby(patient.values).max().reindex(group.index).where(is_psoriasis)
    need = severity.isna() & pasi.notna()
    c1, c2 = pasi_cutoffs
    severity[need] = pd.cut(pasi[need], [-np.inf, c1, c2, np.inf], labels=["mild", "moderate", "severe"],
                            right=False).astype(object)
    healthy = group.eq(E.HEALTHY)
    severity = severity.mask(healthy, E.HEALTHY)
    patients = pd.DataFrame({"group": group.where(group.notna(), "unspecified"),
                             "severity": severity.where(severity.notna(), "unspecified"), "pasi": pasi,
                             "treatment": treatment.reindex(group.index).fillna("").mask(healthy, "")})

    local = L.local_severity_values(m, site)
    skin_type = _text(get("region")).str.lower().map(E.SKIN_ALIASES).where(compartment.ne("gut"))
    body_site = _text(get("region_location")).where(_text(get("region_location")).ne(""),
                                                    np.where(compartment.eq("gut"), "faecal", ""))
    rows = pd.DataFrame({"sample_id": sample, "study": study, "patient": patient, "site": site.astype(str),
                         "compartment": compartment, "raw_timepoint": raw_tp, "lesion_rank": lesion_rank,
                         "local_severity": local, "global_severity": global_score, "skin_type": skin_type,
                         "body_site": body_site,
                         "stage": _text(get("stage")).str.lower().replace({"none": "", "unknown": "", "nan": ""}),
                         # the metadata file a row comes from (combined metadata: the first of its files)
                         "metadata_file": _text(get("_files")).str.split(",").str[0].str.strip(),
                         # the file(s) its global / local severity comes from (combined metadata: discovery)
                         "global_from": _text(get("_from_global_severity")),
                         "local_from": _text(get("_from_local_severity")),
                         # sequencing run / plate of the sample (batch.py); empty where the file has none
                         "batch": _text(get("batch")),
                         }).reset_index(drop=True)
    one_file = "" if isinstance(path, pd.DataFrame) else os.path.basename(str(path))   # manual mode: one file
    for c, src in (("global_severity", "global_from"), ("local_severity", "local_from")):
        fill = rows[src].eq("") & pd.to_numeric(rows[c], errors="coerce").notna()
        rows.loc[fill, src] = rows.loc[fill, "metadata_file"].where(rows.loc[fill, "metadata_file"].ne(""), one_file)
    rows["group"] = rows["patient"].map(patients["group"])
    dup = rows["sample_id"].ne("") & rows.duplicated(["study", "sample_id"], keep=False)
    if dup.any():
        notes.append(f"[metadata] {int(dup.sum())} rows share a sample_id within a study (e.g. "
                     f"{rows.loc[dup, 'sample_id'].iloc[0]}); those samples are matched on patient, site and timepoint")
    rows["id_unique"] = rows["sample_id"].ne("") & ~dup
    label = "the combined metadata (in memory)" if isinstance(path, pd.DataFrame) else path   # never print a table
    notes.insert(0, f"[metadata] {label}: {len(rows)} rows, {len(patients)} patients in studies "
                    f"{', '.join(sorted(rows['study'].unique()))}. Group, severity, PASI, global and local severity, "
                    f"skin type and body site of every dataset come from this file only.")
    return MetadataReference(str(label), rows, patients, notes, persons=persons)


# columns that can hold an id with the numbers of several studies ('1393_901_1394_902')
ID_LINK_COLUMNS = ("subject", "observation_unit", "observation_unit_identifier")


def _link_persons(m: pd.DataFrame, study: pd.Series, patient: pd.Series) -> tuple[dict, list]:
    """{patient: person} for the patients who are in more than one study: a metadata row whose subject or observation
    unit holds the numbers of two studies ('1393_901_1394_902') links its own patient to the patients those numbers
    stand for (2230|22 and 1947|13). Links are only made between studies: two patients of the SAME study in one
    person means the ids contradict each other; such a group is not linked and is listed in the notes."""
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for c in [c for c in ID_LINK_COLUMNS if c in m]:
        for value, own in zip(_text(m[c]).values, patient.values):
            group = {f"{s}|{norm_subject(n)}" for s, n in study_numbers(value).items()} | {own}
            if len({g.split("|", 1)[0] for g in group}) >= 2:          # numbers of at least two studies
                first = find(own)
                for g in group:
                    parent[find(g)] = first
    components = {}
    for x in parent:
        components.setdefault(find(x), set()).add(x)
    persons, conflicts = {}, []
    for members in components.values():
        if len(members) < 2:
            continue
        studies = [x.split("|", 1)[0] for x in members]
        if len(set(studies)) < len(studies):
            conflicts.append(" = ".join(sorted(members)))
            continue
        person = " = ".join(sorted(members))
        persons.update({x: person for x in members})
    notes = []
    if persons:
        ex = sorted(set(persons.values()))
        notes.append(f"[metadata] {len(ex)} person(s) are in more than one study (e.g. {ex[0]}): each study keeps its "
                     f"own patient number, and tests that pool studies move the samples of one person together")
    if conflicts:
        notes.append(f"[metadata] {len(conflicts)} group(s) of ids link two patients of the same study (e.g. "
                     f"{conflicts[0]}); they contradict each other and are not linked: check the subject / observation "
                     f"unit ids")
    return persons, notes


def apply_patient_metadata(datasets: dict, ref: MetadataReference | None) -> list:
    """group, severity, PASI and treatment of every sample from the metadata file (by patient). Patients not in
    the file: 'unspecified', no treatment."""
    notes = []
    for name, ds in datasets.items():
        md = ds.md
        pat = (ref.patients.reindex(md["patient"].astype(str)) if ref is not None
               else pd.DataFrame(index=md["patient"].astype(str), columns=["group", "severity", "pasi", "treatment"]))
        md["group"] = pd.array(pat["group"].where(pat["group"].notna(), "unspecified").values, dtype=object)
        md["severity"] = pd.array(pat["severity"].where(pat["severity"].notna(), "unspecified").values, dtype=object)
        md["pasi"] = pd.to_numeric(pat["pasi"], errors="coerce").values
        tr = pat["treatment"] if "treatment" in pat else pd.Series("", index=pat.index)
        md["treatment"] = pd.array(tr.where(tr.notna(), "").astype(object).values, dtype=object)
        missing = pat["group"].isna().values
        if missing.any():
            notes.append(f"[{name}] {md.loc[missing, 'patient'].nunique()} patient(s) are not in the metadata file "
                         f"(e.g. {sorted(md.loc[missing, 'patient'].unique())[:5]}): group and severity 'unspecified', "
                         f"no scores")
    return notes


def _ref_timepoints(ref: MetadataReference, tab: pd.DataFrame) -> pd.Series:
    """Canonical timepoint of every metadata row: the mapping of the microbiome dataset of the row's own site (a gut
    row: Gut microbiome; a skin row: Skin microbiome) for that study and label, else of either microbiome dataset,
    else the 'Metadata file' rows of the timepoint table. A label that both microbiome files use can mean a
    different visit in each (e.g. `d1` the baseline of the skin and the mid visit of the gut): a row follows the
    file of its own site."""
    lookup, own = {}, {}
    for r in tab.to_dict("records"):
        key = (str(r["study"]), str(r["label in file"]))
        if r["dataset"] in MICROBIOME_LABELS:
            own[(r["dataset"],) + key] = r["timepoint"]
        if r["dataset"] in MICROBIOME_LABELS + (METADATA_LABEL,):
            lookup.setdefault(key, r["timepoint"])
    raw = ref.rows["raw_timepoint"].astype(object).where(ref.rows["raw_timepoint"].notna(), NO_LABEL).astype(str)
    site = ref.rows["site"].astype(str) if "site" in ref.rows else pd.Series("", index=ref.rows.index)
    dataset = site.map(lambda s: "Gut microbiome" if s == "gut" else "Skin microbiome" if s in SKIN_SITES else "")
    return pd.Series([own.get((d, s, l)) or lookup.get((s, l)) or _override_timepoint(s, l) or "baseline"
                      for d, s, l in zip(dataset, ref.rows["study"].astype(str), raw)], index=ref.rows.index)


LESIONAL_ROWS = ("lesional", "blister-lesional")


def _ignore_zero_global(rows: pd.DataFrame) -> tuple[pd.DataFrame, str | None]:
    """A global severity is one score per visit. A 0 on a patient's non-lesional row (non-lesional or nostril skin,
    blister, plasma, gut ...) while the lesional rows of that visit have a score is not a score: it is ignored, so
    the row takes the visit's score. Returns (rows, note)."""
    v = pd.to_numeric(rows["global_severity"], errors="coerce")
    keys = [rows["study"].astype(str), rows["patient"].astype(str),
            rows["timepoint"].astype(object).where(rows["timepoint"].notna(), "").astype(str)]
    lesional = rows["site"].astype(str).isin(LESIONAL_ROWS)
    les_max = v.where(lesional).groupby(keys, dropna=False).transform("max")
    bad = ~lesional & v.eq(0) & les_max.gt(0) & ~rows["group"].astype(str).eq(E.HEALTHY)
    if not bad.any():
        return rows, None
    rows = rows.copy()
    rows.loc[bad, "global_severity"] = np.nan
    if "global_from" in rows:
        rows.loc[bad, "global_from"] = ""
    n_visits = len(set(zip(*(k[bad] for k in keys))))
    return rows, (f"[metadata] {int(bad.sum())} non-lesional row(s) of {n_visits} visit(s) have global severity 0 "
                  f"while the lesional rows of the same visit have a score: the 0 is ignored (a global severity is "
                  f"one score per visit), so those samples get the visit's score")


def _visit_stages(rows: pd.DataFrame) -> tuple[dict, list]:
    """The stage of every visit from the metadata rows (study, patient, canonical timepoint). A stage can rise over
    the visits but never fall (studies.toml stage_order): a visit with a lower stage than an earlier visit keeps the
    earlier, higher one. Several stages at one visit: the highest. Labels without an order (FMF ...) are kept as
    written and not compared. Returns ({(study, patient): [(order, timepoint, stage)]}, notes)."""
    if "stage" not in rows:
        return {}, []
    ranks = SC.stage_ranks()
    order = {t: i for i, t in enumerate(E.TIMEPOINT_ORDER)}
    r = rows[rows["stage"].astype(str).ne("") & rows["timepoint"].isin(list(order))]
    out, lowered, rising, several = {}, [], set(), 0
    for (study, patient), g in r.groupby(["study", "patient"]):
        seq, best = [], None                                     # best: (level, label) so far
        for tp in sorted(g["timepoint"].unique(), key=order.get):
            labels = list(dict.fromkeys(g.loc[g["timepoint"].eq(tp), "stage"].astype(str)))
            several += len(labels) > 1
            ranked = [x for x in labels if x in ranks]
            stage = max(ranked, key=ranks.get) if ranked else labels[0]
            if stage in ranks and best is not None:
                if ranks[stage] < best[0]:
                    lowered.append((patient, tp, stage, best[1]))
                    stage = best[1]
                elif ranks[stage] > best[0]:
                    rising.add(patient)
            if stage in ranks and (best is None or ranks[stage] > best[0]):
                best = (ranks[stage], stage)
            seq.append((order[tp], tp, stage))
        out[(study, patient)] = seq
    notes = []
    if rising:
        notes.append(f"[metadata] stages per visit: {len(rising)} patient(s) reach a higher stage at a later visit; "
                     f"every sample has the stage of its visit (or of the last earlier visit with a stage)")
    if several:
        notes.append(f"[metadata] {several} visit(s) have more than one stage in the metadata rows: the highest is used")
    if lowered:
        p, tp, rec, used = lowered[0]
        notes.append(f"[metadata] {len(lowered)} visit(s) of {len({x[0] for x in lowered})} patient(s) have a LOWER "
                     f"stage than an earlier visit (e.g. {p} at {tp}: {rec.upper()} after {used.upper()}). A stage "
                     f"never falls, so the earlier stage is used; check these visits in the metadata file")
    return out, notes


def _stage_at(seq: list, tp) -> str | None:
    """The stage of a visit: its own, else the last earlier visit's; before the first staged visit the first stage
    (as the patient's stage)."""
    order = {t: i for i, t in enumerate(E.TIMEPOINT_ORDER)}
    if not seq or tp not in order:
        return None
    earlier = [s for o, _, s in seq if o <= order[tp]]
    return earlier[-1] if earlier else seq[0][2]


def _visit_global_severity(rows: pd.DataFrame) -> tuple[pd.Series, str | None]:
    """Global severity per visit (study, patient, canonical timepoint) from the metadata rows: the value when every
    row of the visit that has one agrees, else missing. Returns (Series, note about disagreeing visits)."""
    known = rows[pd.to_numeric(rows["global_severity"], errors="coerce").notna()].copy()
    known["v"] = pd.to_numeric(known["global_severity"], errors="coerce")
    stats = known.groupby(["study", "patient", "timepoint"])["v"].agg(["min", "max"])
    agree = np.isclose(stats["min"], stats["max"])
    visit, conflict = stats.loc[agree, "max"], stats.loc[~agree]
    src = known["global_from"] if "global_from" in known else pd.Series("", index=known.index)
    files = known.assign(_src=src.astype(str)).groupby(["study", "patient", "timepoint"])["_src"].agg(
        lambda s: ", ".join(dict.fromkeys(f for v in s for f in str(v).split(", ") if f)))
    visit.attrs["files"] = files.reindex(visit.index).to_dict()       # where each visit's value comes from
    if not len(conflict):
        return visit, None
    raw = known["raw_timepoint"].astype(object).where(known["raw_timepoint"].notna(), NO_LABEL).astype(str)
    known = known.assign(raw=raw.values)
    hit = known.merge(conflict.reset_index()[["study", "patient", "timepoint"]])
    several_codes = (hit.groupby(["study", "patient", "timepoint"])["raw"].nunique() > 1)
    ex = []
    for (sd, pat, t), g in list(hit.groupby(["study", "patient", "timepoint"]))[:3]:
        g = g.assign(_src=g["global_from"].astype(str) if "global_from" in g else "")
        parts = g.groupby(["raw", "site", "_src"])["v"].agg(lambda v: "/".join(f"{x:g}" for x in sorted(set(v))))
        ex.append(f"{pat.split('|')[-1]} at {t}: " + ", ".join(
            f"{v} ({site}, file timepoint '{r}'" + (f", {f}" if f else "") + ")" for (r, site, f), v in parts.items()))
    why = []
    if several_codes.any():
        why.append(f"in {int(several_codes.sum())} of them, several timepoint codes of the metadata file are mapped "
                   f"to the same timepoint (check 'Timepoint labels')")
    if (~several_codes).any():
        why.append(f"in {int((~several_codes).sum())}, the rows of one timepoint code disagree (in one file, or "
                   f"between the files named in the example)")
    note = (f"[metadata] {len(conflict)} visit(s) (same study, patient and timepoint) have different global severity "
            f"values in different rows: {'; '.join(why)}. A sample matched to a row keeps that row's value; other "
            f"samples of these visits have no global severity (nothing is averaged or maximised). E.g. "
            + "; ".join(ex))
    return visit, note


def apply_sample_metadata(datasets: dict, ref: MetadataReference | None, tab: pd.DataFrame | None) -> list:
    """global severity (per visit), local severity, skin type and body site of every sample from the metadata
    file. Run after the timepoint mapping: the timepoint of a match is the canonical one."""
    notes = []
    if ref is None:
        for ds in datasets.values():
            for c in ("local_severity", "global_severity", "skin_type", "body_site"):
                ds.md[c] = np.nan
            ds.md["batch"] = ""
            ds.metadata_match = None
        return ["[metadata] no metadata file: group, severity and scores are missing for every dataset"]
    rows = ref.rows.copy()
    rows["timepoint"] = _ref_timepoints(ref, tab) if tab is not None else "baseline"
    # global severity = the score of ONE visit (study + patient + timepoint). A sample matched to a metadata row
    # keeps that row's own value; otherwise it takes the visit's value, but only when all rows of the visit agree.
    # Nothing is taken from another timepoint, and nothing is averaged or maximised.
    rows, zero_note = _ignore_zero_global(rows)
    if zero_note:
        notes.append(zero_note)
    stages, stage_notes = _visit_stages(rows)
    notes += stage_notes
    visit, conflict_note = _visit_global_severity(rows)
    all_visits = set(zip(rows["study"], rows["patient"], rows["timepoint"]))
    if conflict_note:
        notes.append(conflict_note)
    by_id = rows[rows["id_unique"]].set_index(["study", "sample_id"], drop=False)
    by_key = {k: g for k, g in rows.groupby(["study", "patient", "site", "timepoint"])}
    for name, ds in datasets.items():
        md = ds.md
        if getattr(ds, "own_lesion_rank", None) is None:     # the dataset's own lesion numbers (codes X1 / X2)
            ds.own_lesion_rank = pd.to_numeric(md["lesion_rank"], errors="coerce").copy()
        own_rank = ds.own_lesion_rank.reindex(md.index)
        tp = md["timepoint"].astype(object).where(md["timepoint"].notna(), "").astype(str)
        if name in R.metadata_id_views():                     # its sample ids are the metadata's ids
            ids = md["sample"].astype(str)
        else:
            ids = (ds.sample_ids.reindex(md.index).fillna("").astype(str) if ds.sample_ids is not None
                   else pd.Series("", index=md.index))
        lesional = md["site"].eq("lesional")
        n_les = lesional.groupby([md["patient"].astype(str).to_numpy(dtype=object), tp.to_numpy(dtype=object)]).transform("sum")
        out = pd.DataFrame(index=md.index, columns=["matched by", "metadata sample", "local_severity", "skin_type",
                                                    "body_site", "local severity from"], dtype=object)
        out["matched by"] = "patient only"
        ambiguous = no_lesion = 0
        own_global, own_from = {}, {}                      # the matched row's own global severity, its file(s)
        own_batch = {}                                     # sequencing run / plate of a sample matched by its id
        for i in md.index:
            study, patient, site = str(md.at[i, "study"]), str(md.at[i, "patient"]), str(md.at[i, "site"])
            row, how = None, None

            def agree(rows):
                """the rows give the same local severity, skin type and body site"""
                return (pd.to_numeric(rows["local_severity"], errors="coerce").nunique(dropna=False) <= 1
                        and bool((rows[["skin_type", "body_site"]].nunique(dropna=False) <= 1).all()))

            def key_match(exclude="", count=True):
                """count=False: only skin type / body site are looked for (the sample has its own local
                severity), so a lesion that cannot be told apart is not a sample without local severity."""
                nonlocal ambiguous, no_lesion
                row, how = None, None
                cand = by_key.get((study, patient, site, tp[i]))
                if cand is not None and exclude:
                    cand = cand[cand["sample_id"].ne(exclude)]
                    cand = cand if len(cand) else None
                if cand is not None and len(cand) == 1 and site == "lesional" and own_rank[i] > 1:
                    no_lesion += count                     # lesion 2 of the table; the metadata file has one lesion
                elif cand is not None and len(cand) == 1:
                    row, how = cand.iloc[0], "patient + site + timepoint"
                elif cand is not None and site == "lesional":
                    # several lesions of the patient at this visit: lesion number 1 = most severe, 2 = less
                    # severe. A sample without its own lesion number (e.g. a blister) is matched to the
                    # most severe lesion (rank 1).
                    hit = cand[pd.to_numeric(cand["lesion_rank"], errors="coerce") == own_rank[i]]
                    if len(hit) > 1 and agree(hit):        # the same lesion in several metadata files (e.g. the
                        hit = hit.iloc[:1]                 # microbiome and the ceramide metadata): one if they agree
                    if len(hit) == 1:
                        row, how = hit.iloc[0], "patient + site + timepoint + lesion number"
                    elif own_rank[i] <= 1 and pd.to_numeric(cand["local_severity"], errors="coerce").notna().any():
                        sc = pd.to_numeric(cand["local_severity"], errors="coerce")
                        top = cand[sc.eq(sc.max())]        # equal values: the lowest lesion number (L1)
                        top = top.loc[pd.to_numeric(top["lesion_rank"], errors="coerce").fillna(np.inf).idxmin()]
                        row, how = top, "patient + site + timepoint + most severe lesion"
                    elif agree(cand):                      # lesions with the same values: either one gives them
                        row, how = cand.iloc[0], "patient + site + timepoint (lesions with equal values)"
                    else:
                        ambiguous += count
                elif cand is not None:                     # several rows of one site: use what they agree on
                    same = cand[["skin_type", "body_site"]].nunique(dropna=False) <= 1
                    row = pd.Series({"sample_id": "", "local_severity": np.nan,
                                     "skin_type": cand["skin_type"].iloc[0] if same["skin_type"] else np.nan,
                                     "body_site": cand["body_site"].iloc[0] if same["body_site"] else np.nan})
                    how = "patient + site + timepoint (several rows)"
                return row, how

            if ids[i] and (study, ids[i]) in by_id.index:
                row, how = by_id.loc[(study, ids[i])], "sample id"
                b = row.get("batch", "")
                own_batch[i] = "" if b is None or (not isinstance(b, str) and pd.isna(b)) else str(b).strip()
                # a blister / plasma row (or a skin row with no score) may lack the local severity, skin type or
                # body site: the skin row of that patient and visit has them. Borrow whichever is missing (a blank
                # local severity counts, even when the matched row is already a 'lesional' row).
                blank = lambda v: v is None or v == "" or (not isinstance(v, str) and pd.isna(v))
                fields = [c for c in ("local_severity", "skin_type", "body_site") if blank(row.get(c))
                          and (c != "local_severity" or site == "lesional")]
                if fields:
                    extra, how2 = key_match(exclude=row["sample_id"], count="local_severity" in fields)
                    got = [c for c in fields if extra is not None and not blank(extra.get(c))]
                    if got:
                        row = row.copy()
                        for c in got:
                            row[c] = extra.get(c)
                            if c == "local_severity":
                                row["local_from"] = extra.get("local_from", "")
                        how = f"sample id; {', '.join(c.replace('_', ' ') for c in got)}: {how2}"
            else:
                row, how = key_match()
            if row is not None:
                out.loc[i, ["matched by", "metadata sample", "local_severity", "skin_type", "body_site",
                            "local severity from"]] = [
                    how, row["sample_id"], row["local_severity"], row["skin_type"], row["body_site"],
                    row.get("local_from", "") if pd.notna(pd.to_numeric(row["local_severity"], errors="coerce"))
                    else ""]
                own_global[i] = row.get("global_severity", np.nan)
                own_from[i] = row.get("global_from", "")
            elif (study, patient, tp[i]) in all_visits:
                out.at[i, "matched by"] = "patient + timepoint"
            if patient not in ref.patients.index:
                out.at[i, "matched by"] = "not in metadata"
        md["batch"] = pd.Series(own_batch, dtype=object).reindex(md.index).fillna("").values  # batch.py
        md["local_severity"] = pd.to_numeric(out["local_severity"], errors="coerce").where(lesional).values
        md["skin_type"] = out["skin_type"].values
        md["body_site"] = out["body_site"].fillna("").values
        keys = list(zip(md["study"].astype(str), md["patient"].astype(str), tp))
        gl = pd.Series(visit.reindex(pd.MultiIndex.from_arrays(
            [md["study"].astype(str), md["patient"].astype(str), tp])).values, index=md.index)
        own = pd.to_numeric(pd.Series(own_global, dtype=object).reindex(md.index), errors="coerce")
        visit_files = visit.attrs.get("files", {})
        # where the global severity comes from: the matched row's file(s), else the files of the visit's rows
        source = pd.Series([f"this sample's row: {own_from.get(i, '')}" if pd.notna(own[i])
                            else (f"visit ({t}): {visit_files.get(k, '')}" if pd.notna(gl[i]) else "")
                            for i, k, t in zip(md.index, keys, tp)], index=md.index, dtype=object)
        gl = own.where(own.notna(), pd.to_numeric(gl, errors="coerce"))
        # a non-lesional / nostril sample of a lesional patient carries the patient's (lesional) score; a 0 in the
        # book is "no local measurement" rather than "healthy", so it takes the lesional value of the same visit.
        nonles = md["site"].isin(["non-lesional", "nostril"]) & ~md["group"].eq(E.HEALTHY)
        if nonles.any():
            les_val = (pd.to_numeric(gl, errors="coerce").where(md["site"].eq("lesional"))
                       .groupby([md["study"].astype(str).to_numpy(dtype=object), md["patient"].astype(str).to_numpy(dtype=object), tp.to_numpy(dtype=object)]).max())
            g0 = nonles & pd.to_numeric(gl, errors="coerce").fillna(0).eq(0)
            if g0.any():
                take = pd.Series([les_val.get((s, p, t), np.nan) for s, p, t in
                                 zip(md["study"].astype(str), md["patient"].astype(str), tp)], index=md.index)
                gl = gl.mask(g0 & take.notna(), take)
                source = source.mask(g0 & take.notna(), "the lesional samples of the visit (a 0 here is no score)")
        md["global_severity"] = gl.mask(md["group"].eq(E.HEALTHY), 0.0).values
        source = source.mask(md["group"].eq(E.HEALTHY), "healthy volunteer: 0")
        out["global severity from"] = source.where(md["global_severity"].notna(), "").values
        if stages:                                         # stage per visit (a stage never falls)
            at = pd.Series([_stage_at(stages.get((s, p)), t) for s, p, t in
                            zip(md["study"].astype(str), md["patient"].astype(str), tp)], index=md.index, dtype=object)
            use = at.notna() & ~md["group"].eq(E.HEALTHY)
            md["severity"] = md["severity"].astype(object).mask(use, at)
        md["lesion_rank"] = own_rank.values
        md["lesion_rank"] = rank_lesions(md)
        ds.metadata_match = out
        counts = out["matched by"].value_counts()
        notes.append(f"[{name}] matched to the metadata file: " + ", ".join(f"{k} {v}" for k, v in counts.items()))
        if ambiguous:
            notes.append(f"[{name}] {ambiguous} lesional sample(s) have no local severity: the patient has several "
                         f"lesions at that visit in the metadata file and the sample has no lesion number (code) or "
                         f"sample id that tells which one")
        if no_lesion:
            notes.append(f"[{name}] {no_lesion} second-lesion sample(s) (code X2 / L2) have no local severity: the "
                         f"metadata file has only one lesion of that patient at that visit")
        left = md["global_severity"].isna()
        if left.any():
            notes.append(f"[{name}] {int(left.sum())} sample(s) of {md.loc[left, 'patient'].nunique()} patient(s) have "
                         f"no global severity in the metadata file at their study, patient and timepoint")
    return notes


# =============================================================== matching patients across files
# A patient is study + number: number 27 in 2230 and number 27 in 1947 can be two different people, so a number is
# only ever compared within its own study. A patient in two studies carries a number of each, written after that
# study's prefix (its study number or its protocol number): '1393_901_1394_902' = 2230 patient 901 = 1947 patient 902.
STUDY_ID_PREFIXES = SC.id_prefixes()                    # studies.toml: id_prefixes of every study
_PREFIX_STUDY = {p.upper(): s for s, prefixes in STUDY_ID_PREFIXES.items() for p in prefixes}


def study_numbers(text) -> dict:
    """{study: patient number} of every '<study prefix>_<number>' in an id (leading zeros dropped).
    '1393_901_1394_902' -> {'2230': '901', '1947': '902'}; '1806_0903' -> {'1806': '903'}; '903_XY' -> {}."""
    tokens = re.findall(r"[A-Za-z0-9]+", str(text))
    out = {}
    for i, t in enumerate(tokens):
        study = _PREFIX_STUDY.get(re.sub(r"^CHDR", "", t.upper()))
        if study is None:
            continue
        for u in tokens[i + 1:]:
            other = _PREFIX_STUDY.get(re.sub(r"^CHDR", "", u.upper()))
            if other == study:                         # '2230_1393_901': both prefixes of one study
                continue
            if other is None and u.isdigit():
                out.setdefault(study, u.lstrip("0") or "0")
            break
    return out


def own_subject(subject, study) -> str:
    """The patient number of `study` in an id that carries study prefixes ('1393_901_1394_902' in 2230 -> '901'), so
    one person written both ways is one patient; any other id is returned unchanged."""
    number = study_numbers(subject).get(str(study))
    return subject if number is None else number


def _subject_keys(subject: str, study: str) -> dict:
    """Ways to read a subject id: as written, or the first / last number in it (leading zeros dropped).
    An id with study prefixes is read by the number after the study's OWN prefix only ('1393_901_1394_902' in 2230 ->
    22); an id that holds only another study's number gets no number at all, so it is never linked to a patient of
    this study with the same number. A leading study number is removed first ('1806_0903' -> '0903')."""
    out = {"as written": subject}
    numbers = study_numbers(subject)
    if study in numbers:
        out["first number"] = out["last number"] = numbers[study]
        return out
    if numbers:                                         # another study's number only
        return out
    rest = re.sub(rf"^\D*{re.escape(study)}(?=\D|$)\D*", "", subject) if study else subject
    numbers = re.findall(r"\d+", rest)
    if numbers:
        out["first number"] = numbers[0].lstrip("0") or "0"
        out["last number"] = numbers[-1].lstrip("0") or "0"
    return out


def match_subjects(ds: Dataset, reference: dict) -> list:
    """Rewrite ds patient keys to the subject ids of the metadata file (reference: {study: set of ids}).
    Per study, every combination of reading rules (as written / first number / last number, on both sides) is
    tried and the one that links most patients is used, e.g. '903_XY' -> 903 = '1806_0903'. Several spellings of
    one number (903_XY, 903_XZ) are taken as the same person; a number that fits two subjects is left unmatched."""
    notes = []
    parts = ds.md["patient"].str.split("|", n=1, expand=True)
    new = ds.md["patient"].copy()
    rules = ("as written", "first number", "last number")
    for study in pd.unique(parts[0]):
        ref = sorted(reference.get(study, ()))
        mine = sorted(set(parts.loc[parts[0] == study, 1]))
        if not mine:
            continue
        if not ref:
            notes.append(f"[{ds.name}] study {study}: the metadata file has no patients of this study, so "
                         f"group, severity and links to other modalities are missing for {len(mine)} patient(s)")
            continue
        best = None
        for rule_ref in rules:
            lookup = {}
            for r in ref:
                k = _subject_keys(r, study).get(rule_ref)
                if k is not None:
                    lookup.setdefault(k, []).append(r)
            for rule_mine in rules:
                mapping, ambiguous = {}, []
                for m in mine:
                    k = _subject_keys(m, study).get(rule_mine)
                    hits = lookup.get(k, [])
                    if len(hits) == 1:
                        mapping[m] = hits[0]
                    elif len(hits) > 1:
                        ambiguous.append(m)
                score = (len(mapping), rule_mine == "as written", rule_ref == "as written")
                if best is None or score > best[0]:
                    best = (score, rule_mine, rule_ref, mapping, ambiguous)
        _, rule_mine, rule_ref, mapping, ambiguous = best
        sel = parts[0] == study
        new[sel] = study + "|" + parts.loc[sel, 1].map(lambda m: mapping.get(m, m))
        missing = [m for m in mine if m not in mapping]
        if mapping:
            ex = next(iter(mapping.items()))
            how = "as written" if rule_mine == rule_ref == "as written" else f"the {rule_mine} of the id"
            notes.append(f"[{ds.name}] study {study}: {len(mapping)} of {len(mine)} patients linked to the metadata "
                         f"file on {how} (e.g. '{ex[0]}' = '{ex[1]}')")
        if missing:
            notes.append(f"[{ds.name}] study {study}: {len(missing)} of {len(mine)} patients not found in the "
                         f"metadata file, e.g. {missing[:6]}; subject ids there look like {ref[:6]}"
                         + (f"; {len(ambiguous)} fit more than one subject there" if ambiguous else ""))
    ds.md["patient"] = new
    return notes


def harmonise(datasets: dict, ref: MetadataReference | None = None, priority=None) -> list:
    """Link every dataset's patients to the subjects of the metadata file, then take group / severity / PASI from
    that file (and from nowhere else). Without a metadata file, patients are linked to the datasets whose ids are
    the metadata's own ids (`priority`, default modalities.metadata_id_views(): the microbiome)."""
    notes = []
    priority = R.metadata_id_views() if priority is None else priority
    order = [n for n in priority if n in datasets] + [n for n in datasets if n not in priority]
    if ref is not None:
        reference, sources = ref.subjects, [n for n in priority if n in datasets]   # microbiome ids = metadata ids
    else:
        sources = [n for n in priority if n in datasets] or order[:1]
        reference = {}
        for n in sources:
            for study, subj in datasets[n].md["patient"].str.split("|", n=1, expand=True).drop_duplicates().itertuples(index=False):
                reference.setdefault(study, set()).add(subj)
    for n in order:
        if n not in sources:
            notes += match_subjects(datasets[n], reference)
    notes += apply_patient_metadata(datasets, ref)
    persons = ref.persons if ref is not None else {}
    for n, ds in datasets.items():
        ds.metadata_ref = ref
        md = ds.md
        md["person"] = md["patient"].astype(str).map(lambda p: persons.get(p, p))   # one id per person
        labelled = md["site"].isin(["lesional", "non-lesional"]).any()
        # skin / blister samples of healthy volunteers: site 'healthy' (reference for lesional and non-lesional)
        if "healthy_match" not in md:
            md["healthy_match"] = ""
        sites = ("lesional", "non-lesional") + (tuple(ds.healthy_sites) if labelled else ())
        site, match = E.to_healthy_site(md["site"], md["group"], sites)
        moved = site.ne(md["site"].astype(object))
        md["healthy_match"] = md["healthy_match"].astype(object).fillna("").where(~moved, match)
        md["site"] = site
        not_lesional = md["site"].ne("lesional")
        md["local_severity"] = pd.to_numeric(md["local_severity"], errors="coerce").mask(not_lesional)
        md["lesion_rank"] = pd.to_numeric(md["lesion_rank"], errors="coerce").mask(not_lesional)
        for site, target in (ds.patient_site.items() if labelled else []):
            move = md["site"].eq(site) & ~md["group"].eq(E.HEALTHY)   # e.g. a patient's blister without a label
            if move.any():
                md.loc[move, "site"] = target
                notes.append(f"[{n}] {int(move.sum())} {ds.site_title(site)} sample(s) of "
                             f"{md.loc[move, 'patient'].nunique()} patient(s) have no lesional / non-lesional label; "
                             f"they are kept as a separate site '{ds.site_title(target)}'")
        ds.md = md[MD_COLS]
    return notes


# =============================================================== timepoints
def _baseline_like(label) -> bool:
    return label in E.TIMEPOINT_FIRST or bool(re.fullmatch(r"(v|t|d|day|w|wk|week|visit|occ|m|month)?[\s_.]*[01]", label))


def _guess(labels) -> dict:
    """Raw labels of one study -> canonical visit: earliest = baseline, latest = follow-up, between = mid.
    Blank and 'not applicable' labels are baseline; if they occur next to labels that do not start at a
    baseline-like name (0, 1, v1, pre ...), those other labels are all taken as later visits.
    Negative day labels (e.g. '-14') are pre-treatment screening -> baseline."""
    real = [l for l in labels if l != NO_LABEL and l not in NOT_APPLICABLE]
    ordered = E.timepoint_levels(pd.DataFrame({"timepoint": real})) if real else []
    out = {l: "baseline" for l in labels}
    later_only = len(real) < len(labels) and ordered and not _baseline_like(ordered[0])
    for i, l in enumerate(ordered):
        last = i == len(ordered) - 1
        out[l] = ("follow-up" if last else "mid") if later_only else ("baseline" if i == 0 else "follow-up" if last else "mid")
    for l in labels:
        if str(l).strip().startswith("-"):
            out[l] = "baseline"
    return out


def _guess_per_file(study: str, labels, by_file: dict) -> dict:
    """label -> timepoint for labels found only in the metadata: proposed on the labels of each metadata file on
    their own (with the study's overrides when they cover that file's labels); a label in several files takes the
    proposal of the file with most rows of it."""
    files = {}
    for label in labels:
        for f in by_file.get((study, label), {}):
            files.setdefault(f, set()).add(label)
    proposal = {}
    for f, own in files.items():
        g = _guess(sorted(own))
        real = [l for l in own if l != NO_LABEL and l.strip().lower() not in NOT_APPLICABLE]
        if real and all(_override_timepoint(study, l) for l in real):
            g = {**g, **{l: _override_timepoint(study, l) for l in real}}
        for label, tp in g.items():
            proposal.setdefault(label, []).append((by_file[(study, label)][f], tp))
    return {label: max(options)[1] for label, options in proposal.items()}


def timepoint_map(datasets: dict, saved: pd.DataFrame | None = None, ref: MetadataReference | None = None,
                  one_metadata_file: bool = True) -> pd.DataFrame:
    """Proposed mapping (dataset, study, raw label) -> canonical timepoint, one row per label in use.
    one_metadata_file=True (manual loading): skin and gut labels come from one metadata file and share a mapping
    per study, with the metadata file's other labels. False (data drive): every data file has its own metadata
    file, so every dataset is proposed on its own labels, and a label of the metadata that no microbiome sample
    uses takes the proposal of the dataset of that study that uses the same label (the codes of the ceramide and
    energy files are not mixed with the microbiome labels). Every other table is read on its own, because its
    labels (0/1/2, 1/3, ...) need not mean the same as another file's.
    `saved` rows override the proposal. Labels of the metadata file that no microbiome sample uses get rows of
    their own ('Metadata file'): they set the timepoint of the metadata rows other datasets are matched to."""
    counts = {}
    same_metadata = R.metadata_id_views()   # datasets whose timepoint labels come from the same metadata file
    labels_of = {n: ds.label for n, ds in datasets.items()}
    for n, ds in datasets.items():
        raw = ds.raw_timepoint.astype(object).where(ds.raw_timepoint.notna(), NO_LABEL)
        for (study, label), k in ds.md.groupby(["study", raw.values]).size().items():
            counts[(n, study, str(label))] = int(k)
    by_file = {}                                  # (study, label) -> {metadata file: rows}: metadata-only labels
    if ref is not None:
        labels_of["_metadata"] = ref.label
        raw = ref.rows["raw_timepoint"].astype(object).where(ref.rows["raw_timepoint"].notna(), NO_LABEL)
        src = (ref.rows["metadata_file"] if "metadata_file" in ref.rows else pd.Series("", index=ref.rows.index))
        for (study, f, label), k in ref.rows.groupby(["study", src.astype(str).values, raw.values]).size().items():
            if not any((n, study, str(label)) in counts for n in same_metadata):
                key = ("_metadata", study, str(label))
                counts[key] = counts.get(key, 0) + int(k)
                by_file.setdefault((study, str(label)), {})[f] = int(k)
    same_file = same_metadata + ("_metadata",) if one_metadata_file else ()
    rows = []
    for study in sorted({k[1] for k in counts}):
        sets = {n: {k[2] for k in counts if k[0] == n and k[1] == study} for n in labels_of}
        shared = _guess(sorted(set().union(*[sets[n] for n in same_file if n in sets])))
        proposed = {}                                            # label -> timepoint proposed for another dataset
        for n, labels in sorted(sets.items(), key=lambda kv: kv[0] == "_metadata"):    # the metadata last
            guess = shared if n in same_file else _guess(sorted(labels))
            if n == "_metadata" and not one_metadata_file:
                # the labels of the metadata of modalities that are not loaded: proposed per metadata file, as
                # that file's data file would be (its codes are not mixed with another file's)
                guess = {**guess, **_guess_per_file(study, labels, by_file)}
                guess = {**guess, **{l: proposed[l] for l in labels if l in proposed}}
            # TIMEPOINT_OVERRIDES are written per study, not per file. Use them only for a file whose labels they
            # cover completely: a file with other codes (e.g. occ 1 / 2 / 3) is read on its own, otherwise one
            # override ('2' = baseline in 1947) could put two of its visits on the same timepoint.
            real = [l for l in labels if l != NO_LABEL and l.strip().lower() not in NOT_APPLICABLE]
            covered = bool(real) and all(_override_timepoint(study, l) for l in real)
            for label in sorted(labels, key=lambda l: (l != NO_LABEL, E._natural_key(l))):
                tp = (_override_timepoint(study, label) if covered else None) or guess.get(label, "baseline")
                if n != "_metadata":
                    proposed.setdefault(label, tp)
                rows.append({"dataset": labels_of[n], "study": study, "label in file": label,
                             "samples": counts[(n, study, label)], "timepoint": tp})
    tab = pd.DataFrame(rows)
    if saved is not None and len(saved) and len(tab):
        key = ["dataset", "study", "label in file"]
        old = saved.astype({c: str for c in key}).drop_duplicates(key).set_index(key)["timepoint"]
        hit = pd.MultiIndex.from_frame(tab[key].astype(str)).map(lambda k: old.get(k, None))
        tab["timepoint"] = [h if isinstance(h, str) and h in CANONICAL_TIMEPOINTS else t
                            for h, t in zip(hit, tab["timepoint"])]
    return tab


def _visit_key(md: pd.DataFrame) -> pd.MultiIndex:
    """study + patient + timepoint: the only key on which a score is shared between samples."""
    return pd.MultiIndex.from_arrays([md["study"].astype(str), md["patient"].astype(str),
                                      md["timepoint"].astype(object).where(md["timepoint"].notna(), "").astype(str)])


def apply_timepoint_map(datasets: dict, tab: pd.DataFrame, ref: MetadataReference | None = None) -> list:
    """Set md['timepoint'] of every dataset from the mapping table, then the visit and sample metadata from the
    metadata file (ref; default: the one harmonise used). Returns notes."""
    if ref is None:
        ref = next((r for r in (getattr(ds, "metadata_ref", None) for ds in datasets.values()) if r is not None), None)
    notes = []
    lookup = {(r["dataset"], str(r["study"]), str(r["label in file"])): r["timepoint"] for r in tab.to_dict("records")}
    for ds in datasets.values():
        raw = ds.raw_timepoint.astype(object).where(ds.raw_timepoint.notna(), NO_LABEL).astype(str)
        tp = [lookup.get((ds.label, s, l), "baseline") for s, l in zip(ds.md["study"].astype(str), raw)]
        ds.md["timepoint"] = pd.array(tp, dtype="string")
        one = ds.md[~(pd.to_numeric(ds.md["lesion_rank"], errors="coerce") > 1)]     # a second lesion is expected
        twice = one.groupby(["patient", "site", "timepoint"]).size()
        if (twice > 1).any():
            notes.append(f"[{ds.name}] {int((twice > 1).sum())} patient / site / timepoint combination(s) have more "
                         f"than one sample; they are averaged. Check the timepoint mapping.")
    for ds in datasets.values():                           # healthy volunteers sampled once (see the engine)
        ds.md["healthy_reference"] = E.timeless_healthy(ds.md.drop(columns="healthy_reference", errors="ignore"))
        n = int(ds.md.loc[ds.md["healthy_reference"], "patient"].nunique())
        several = int(ds.md.loc[ds.md["group"].eq(E.HEALTHY) & ~ds.md["healthy_reference"], "patient"].nunique())
        if n and ds.md.loc[~ds.md["healthy_reference"], "timepoint"].nunique() > 1:
            notes.append(f"[{ds.name}] {n} healthy volunteer(s) were sampled at one timepoint only: they are the "
                         f"reference at every timepoint"
                         + (f"; {several} with several timepoints keep their own timepoints" if several else ""))
    return notes + apply_sample_metadata(datasets, ref, tab)


# =============================================================== overview tables
def coverage(datasets: dict) -> pd.DataFrame:
    """Patients per study and timepoint for every modality and site."""
    cols = {}
    for ds in datasets.values():
        for site in ds.sites:
            m = ds.md[ds.md["site"] == site]
            name = ds.label if len(ds.sites) == 1 else f"{ds.label} · {ds.site_title(site)}"
            cols[name] = m.groupby(["study", m["timepoint"].astype(object)])["patient"].nunique()
    tab = pd.DataFrame(cols).fillna(0).astype(int)
    tab.index.names = ["study", "timepoint"]
    order = {t: i for i, t in enumerate(CANONICAL_TIMEPOINTS)}
    tab = tab.reset_index()
    return tab.sort_values(["study", "timepoint"], key=lambda s: s.map(order) if s.name == "timepoint" else s).reset_index(drop=True)
