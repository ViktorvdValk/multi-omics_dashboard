"""
omics_loaders.py -- loaders for the SKINERGY modalities: DRAFTS, written before the first files exist.

The formats below are assumptions (the usual exports of each platform); when the first real file arrives, hermes
describes it in a dataset card (intake.py) and Claude adjusts the reader here. Every loader keeps the data where it
is: it reads the file, takes sample ids from it, and takes study, subject, visit and site from the METADATA FILE
(by sample id), as the energy loader does.

    transcriptomics   genes x samples counts (RNA-seq: featureCounts / STAR / salmon merged): first column the gene
                      (Ensembl id or symbol), an optional gene-name column, then one column per sample (its sample
                      id). Counts are normalised with median-of-ratios size factors (as DESeq2; plain counts per
                      million would let a few strongly induced genes push all others down) and scaled to counts per
                      million; genes with at least 1 CPM in 20% of the samples, of those the TOP_GENES most variable
                      plus the signature genes (signatures.py).
    proteomics        Olink-style long table (SampleID, Assay, NPX; UniProt / Panel optional) or a wide table
                      (sample id + one column per protein). NPX is log2: stored as 2^NPX so ln works as elsewhere.
    metabolomics      LC-MS: wide (sample id + one column per metabolite) or long (sample id, metabolite, value;
                      HMDB optional).
    lipidomics        tape-strip lipids: wide (sample id + one column per species, e.g. 'PC 34:1', 'TG 52:2',
                      'Cer 42:1;O2') or long (sample id, lipid, value). Class and chain length from the name.
    maldi             MALDI-MSI exported per region of interest: sample id, region (epidermis, dermis ...; optional),
                      one column per m/z (or annotation). A feature is '<m/z> | <region>'.
    spatial           one row per cell (imaging mass cytometry) or spot (spatial transcriptomics): sample id, cell
                      type (or cluster / niche), region optional. A feature is the share of the sample's cells
                      (spots) of that type, per region when there is one.

Site of a sample (metadata row): healthy volunteers' skin -> 'healthy'; a sample source or site naming plasma /
serum -> 'plasma', blood / PBMC / PAXgene -> 'blood'; else the lesion status (lesional / non-lesional); else the
part chosen on Data setup.
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

import datasets as DS
import skin_engine as E

TOP_GENES = 2000
MIN_CPM, MIN_CPM_SHARE = 1.0, 0.2
MAX_FEATURES = 2000                       # MALDI m/z x region: the most variable ones
ENSEMBL = re.compile(r"^ENS[A-Z]*G\d{6,}(\.\d+)?$")
GENE_HEADERS = {"gene_id", "geneid", "gene", "gene_name", "genename", "symbol", "gene_symbol", "ensembl_gene_id",
                "ensembl_id", "hgnc_symbol"}
LIPID = re.compile(r"^\s*(?P<cls>PC|PE|PI|PS|PG|PA|LPC|LPE|LPI|LPS|SM|Cer|HexCer|Hex2Cer|TG|TAG|DG|DAG|MG|CE|FA|FFA"
                   r"|CAR|AcCa|ST|Chol|PE-O|PE-P|PC-O|PC-P)[\s\(_-]*(?P<c>\d{1,2}):(?P<db>\d{1,2})", re.I)
MZ = re.compile(r"^\s*(m/?z\s*[:=]?\s*)?(?P<mz>\d{2,4}\.\d{2,6})\s*$", re.I)
HMDB = re.compile(r"^HMDB\d{5,7}$", re.I)
CELLTYPE_HEADERS = {"cell_type", "celltype", "phenotype", "cluster", "niche", "annotation", "cell_annotation",
                    "cell_class", "population"}
REGION_HEADERS = {"region", "roi", "layer", "compartment", "tissue_region", "annotation_region"}
SAMPLE_HEADERS = {"sample_id", "sampleid", "sample", "lcab_id", "sample_name", "biopsy_id", "slide_sample"}


def norm(c) -> str:
    return re.sub(r"[\s\-]+", "_", str(c).strip().lower())


def _col(df: pd.DataFrame, names) -> str | None:
    return next((c for c in df.columns if norm(c) in names), None)


# =============================================================== metadata
def metadata_lookup(combined: pd.DataFrame | None, study: str) -> dict:
    """sample id (lower case) -> metadata row (dict); rows of the file's own study first."""
    if combined is None or combined.empty or "sample_id" not in combined:
        return {}
    rows = combined.assign(_sid=combined["sample_id"].fillna("").astype(str).str.strip().str.lower(),
                           _study=combined["study"].fillna("").astype(str).str.strip())
    rows = rows[rows["_sid"].ne("")]
    out = {r["_sid"]: r for r in rows[rows["_study"] != str(study)].to_dict("records")}
    out.update({r["_sid"]: r for r in rows[rows["_study"] == str(study)].to_dict("records")})
    return out


def site_of(row: dict, part: str = "") -> str:
    text = " ".join(str(row.get(k) or "") for k in ("sample_source", "site", "region_location")).lower()
    if re.search(r"plasma|serum", text):
        return "plasma"
    if re.search(r"\bblood\b|pbmc|paxgene", text):
        return "blood"
    if str(row.get("group") or "").strip().lower() in E.HEALTHY_LABELS | {"healthy volunteer", "hv"}:
        return "healthy"
    les = str(row.get("lesion_status") or "").strip().lower().replace(" ", "-").replace("_", "-")
    les = E.SITE_ALIASES.get(les, les)
    if les in ("lesional", "non-lesional"):
        return les
    return part if part and part not in ("-", "from metadata") else "lesional"


def tidy_from_matrix(mat: pd.DataFrame, study: str, combined, name: str, part: str = "") -> tuple[pd.DataFrame, list]:
    """samples x features (index: the file's sample ids) -> tidy long table with study, subject, timepoint and site
    from the metadata file. Samples without a metadata row are left out (counted in a note)."""
    notes = []
    look = metadata_lookup(combined, study)
    sid = pd.Index([str(s).strip() for s in mat.index])
    found = [look.get(s.lower()) for s in sid]
    keep = np.array([f is not None for f in found])
    if (~keep).any():
        notes.append(f"[{name}] {int((~keep).sum())} of {len(sid)} sample(s) have no row in the metadata file and are "
                     f"left out (e.g. {list(sid[~keep][:4])})")
    if not keep.any():
        raise ValueError(f"[{name}] none of the {len(sid)} sample ids (e.g. {list(sid[:4])}) is a sample_id of the "
                         f"metadata file")
    m = mat.loc[keep].copy()
    rows = [f for f in found if f is not None]
    m.index = pd.Index([s for s, k in zip(sid, keep) if k], name="_sample_id")
    info = pd.DataFrame({"_sample_id": m.index,
                         "study": [DS.norm_study(r.get("study") or study) for r in rows],
                         "subject": [DS.norm_subject(r.get("subject")) for r in rows],
                         "timepoint": [r.get("timepoint") for r in rows],
                         "site": [site_of(r, part) for r in rows]})
    long = m.reset_index().melt(id_vars="_sample_id", var_name="feature", value_name="value")
    tidy = long.merge(info, on="_sample_id", how="left")
    tidy["timepoint"] = DS.norm_timepoint(tidy["timepoint"])
    tidy["lesion"] = ""
    tidy["_second_lesion"] = False
    tidy["_healthy_site"] = tidy["site"].eq("healthy")
    tidy["value"] = pd.to_numeric(tidy["value"], errors="coerce")
    return tidy, notes


def _numeric(df: pd.DataFrame) -> pd.DataFrame:
    return df.apply(lambda c: pd.to_numeric(c.astype(str).str.replace(",", ".", regex=False), errors="coerce"))


def _wide_by_sample(raw: pd.DataFrame, name: str) -> pd.DataFrame:
    """A wide table with a sample id column -> samples x features (numeric columns only)."""
    sc = _col(raw, SAMPLE_HEADERS | set(DS.ID_COLUMNS))
    if sc is None:
        raise ValueError(f"[{name}] no sample id column (sample_id, LCAB_ID ...). Columns: {list(raw.columns)[:8]}")
    body = raw.set_index(raw[sc].astype(str).str.strip())
    body = body.drop(columns=[sc] + [c for c in body.columns if norm(c) in DS.COLUMN_ALIASES["subject"]
                                     + DS.COLUMN_ALIASES["timepoint"] + DS.COLUMN_ALIASES["study"]
                                     + DS.COLUMN_ALIASES["site"] + DS.METADATA_COLUMNS])
    num = _numeric(body)
    return num.loc[:, num.notna().any()]


def _long_to_wide(raw: pd.DataFrame, feature_names, value_names, name: str) -> pd.DataFrame | None:
    sc = _col(raw, SAMPLE_HEADERS | set(DS.ID_COLUMNS))
    fc, vc = _col(raw, feature_names), _col(raw, value_names)
    if sc is None or fc is None or vc is None:
        return None
    t = pd.DataFrame({"s": raw[sc].astype(str).str.strip(), "f": raw[fc].astype(str).str.strip(),
                      "v": pd.to_numeric(raw[vc].astype(str).str.replace(",", ".", regex=False), errors="coerce")})
    return t.pivot_table(index="s", columns="f", values="v", aggfunc="mean")


# =============================================================== transcriptomics
def recognise_transcriptomics(head: pd.DataFrame) -> str:
    first = head.iloc[1:, 0].astype(str).str.strip()
    if int(first.str.match(ENSEMBL).sum()) >= 3:
        return "gene expression table (Ensembl gene ids)"
    top = {norm(c) for c in head.iloc[0, :2]}
    if top & GENE_HEADERS:
        body = _numeric(head.iloc[1:6, 2:])
        if int((body.notna().mean() > 0.8).sum()) >= 3:
            return "gene expression table (gene column and sample columns)"
    return ""


def counts_matrix(raw: pd.DataFrame, name: str = "transcriptomics") -> tuple[pd.DataFrame, list]:
    """genes x samples counts -> samples x genes (symbols when a gene-name column exists, else the ids)."""
    notes = []
    df = raw.copy()
    id_col = df.columns[0]
    name_col = next((c for c in df.columns[1:3] if norm(c) in {"gene_name", "genename", "symbol", "gene_symbol",
                                                                 "hgnc_symbol", "gene"}), None)
    genes = df[name_col].astype(str).str.strip() if name_col is not None else df[id_col].astype(str).str.strip()
    genes = genes.where(genes.ne("") & genes.ne("nan"), df[id_col].astype(str).str.strip())
    skip = {id_col, name_col} | {c for c in df.columns if norm(c) in {"chr", "start", "end", "strand", "length",
                                                                         "gene_type", "gene_biotype", "description"}}
    counts = _numeric(df[[c for c in df.columns if c not in skip]])
    counts = counts.loc[:, counts.notna().mean() > 0.9].fillna(0)
    counts.index = genes.values
    dup = int(counts.index.duplicated().sum())
    if dup:
        notes.append(f"[{name}] {dup} gene name(s) occur more than once: their counts are summed")
        counts = counts.groupby(level=0).sum()
    if name_col is None and counts.index.str.match(ENSEMBL).mean() > 0.5:
        notes.append(f"[{name}] genes are Ensembl ids (no gene-name column): pathway scores need gene symbols")
    return counts.T, notes


def size_factors(counts: pd.DataFrame) -> pd.Series:
    """Median-of-ratios size factors (as in DESeq2): robust to a few genes that change a lot, unlike plain CPM."""
    pos = counts.loc[:, (counts > 0).all(axis=0)]
    if pos.shape[1] < 10:
        return counts.sum(axis=1) / counts.sum(axis=1).median()
    logs = np.log(pos)
    sf = np.exp((logs - logs.mean(axis=0)).median(axis=1))
    return sf / sf.median()


def filter_genes(counts: pd.DataFrame, keep_genes=()) -> tuple[pd.DataFrame, list]:
    """samples x genes counts -> samples x genes normalised counts per million (median-of-ratios size factors, then
    scaled to a million per median sample): expressed genes, the most variable TOP_GENES plus keep_genes."""
    sf = size_factors(counts).replace(0, np.nan)
    norm_counts = counts.div(sf, axis=0)
    cpm = norm_counts / counts.sum(axis=1).median() * 1e6
    expressed = (cpm >= MIN_CPM).mean() >= MIN_CPM_SHARE
    cpm = cpm.loc[:, expressed]
    var = np.log2(cpm + 1).var().sort_values(ascending=False)
    want = {g.upper() for g in keep_genes}
    keep = list(var.index[:TOP_GENES]) + [g for g in cpm.columns if g.upper() in want and g not in var.index[:TOP_GENES]]
    notes = [f"{int(expressed.sum())} of {len(expressed)} genes expressed (CPM >= {MIN_CPM:g} in "
             f"{MIN_CPM_SHARE:.0%} of samples); {len(keep)} kept (the {TOP_GENES} most variable and the signature "
             f"genes)"]
    return cpm[keep], notes


# =============================================================== proteomics
def recognise_proteomics(head: pd.DataFrame) -> str:
    cells = {norm(v) for v in head.iloc[0].values}
    if "npx" in cells and cells & {"assay", "uniprot", "olinkid", "olink_id"}:
        return "Olink table (NPX)"
    return ""


def proteomics_matrix(raw: pd.DataFrame, name: str = "proteomics") -> tuple[pd.DataFrame, list]:
    wide = _long_to_wide(raw, {"assay", "protein", "target"}, {"npx", "value"}, name)
    if wide is None:
        wide = _wide_by_sample(raw, name)
    return np.power(2.0, wide), [f"[{name}] NPX (log2) stored as 2^NPX"]


# =============================================================== metabolomics
def recognise_metabolomics(head: pd.DataFrame) -> str:
    cells = [str(v).strip() for v in head.iloc[:6].values.ravel()]
    if sum(bool(HMDB.match(c)) for c in cells) >= 3:
        return "metabolite table (HMDB ids)"
    top = {norm(c) for c in head.iloc[0].values}
    if top & {"metabolite", "compound", "biochemical", "chemical_name", "metabolite_name"} and top & {"value", "area",
                                                                                                   "intensity",
                                                                                                   "concentration"}:
        return "metabolite table (long)"
    if top & (SAMPLE_HEADERS | set(DS.ID_COLUMNS)) and head.shape[1] >= 25:
        names = [str(c) for c in head.iloc[0].values]
        other = sum(bool(LIPID.match(c) or MZ.match(c)) for c in names)     # lipid species or m/z: not this one
        num = _numeric(head.iloc[1:6, :]).notna().mean()
        if other < 0.2 * len(names) and int((num > 0.8).sum()) >= 20:
            return "metabolite table (wide, 20 or more compounds)"
    return ""


def metabolomics_matrix(raw: pd.DataFrame, name: str = "metabolomics") -> tuple[pd.DataFrame, list]:
    wide = _long_to_wide(raw, {"metabolite", "compound", "biochemical", "chemical_name", "metabolite_name"},
                         {"value", "area", "intensity", "concentration"}, name)
    if wide is None:
        wide = _wide_by_sample(raw, name)
    return wide, []


# =============================================================== lipidomics
def recognise_lipidomics(head: pd.DataFrame) -> str:
    cells = [str(v) for v in head.iloc[:6].values.ravel()]
    classes = {LIPID.match(c).group("cls").upper() for c in cells if LIPID.match(c)}
    if len(classes) >= 3 and classes - {"CER", "HEXCER", "HEX2CER"}:
        return "lipid species (" + ", ".join(sorted(classes)[:6]) + ")"
    return ""


def lipidomics_matrix(raw: pd.DataFrame, name: str = "lipidomics") -> tuple[pd.DataFrame, list]:
    wide = _long_to_wide(raw, {"lipid", "species", "lipid_species", "name"}, {"value", "area", "intensity",
                                                                               "concentration"}, name)
    if wide is None:
        wide = _wide_by_sample(raw, name)
    return wide, []


def lipid_info(features) -> pd.DataFrame:
    """Class, total carbons and double bonds of every lipid name ('' / NaN when it does not parse)."""
    rows = []
    for f in features:
        m = LIPID.match(str(f))
        rows.append({"feature": f, "lipid_class": m.group("cls").upper() if m else "other",
                     "carbons": int(m.group("c")) if m else np.nan, "double_bonds": int(m.group("db")) if m else np.nan})
    return pd.DataFrame(rows).set_index("feature")


SHORT_CER, LONG_CER = 40, 44      # total carbons of a ceramide: at most 40 = short chain, at least 44 = long chain


def class_shares(mat: pd.DataFrame, info: pd.DataFrame) -> pd.DataFrame:
    """Share (%) of the total per lipid class, per sample, and ln(short / long chain ceramides) ('cer_short_long':
    total carbons at most 40 vs at least 44; type 2 inflammation shifts atopic skin to short chains)."""
    info = info.reindex(mat.columns)
    cls = info["lipid_class"].fillna("other")
    total = mat.sum(axis=1).replace(0, np.nan)
    out = (100 * mat.T.groupby(cls.values).sum().T.div(total, axis=0)).add_prefix("share_")
    cer = cls.eq("CER")
    short = mat.loc[:, cer & info["carbons"].le(SHORT_CER)].sum(axis=1)
    long_ = mat.loc[:, cer & info["carbons"].ge(LONG_CER)].sum(axis=1)
    if cer.any():
        out["cer_short_long"] = np.log(short.where(short > 0) / long_.where(long_ > 0))
    return out


# =============================================================== MALDI-MSI
def recognise_maldi(head: pd.DataFrame) -> str:
    n = sum(bool(MZ.match(str(c))) for c in head.iloc[0].values)
    return f"m/z columns ({n})" if n >= 5 else ""


def maldi_matrix(raw: pd.DataFrame, name: str = "maldi") -> tuple[pd.DataFrame, list]:
    notes = []
    sc = _col(raw, SAMPLE_HEADERS | set(DS.ID_COLUMNS))
    if sc is None:
        raise ValueError(f"[{name}] no sample id column")
    rc = _col(raw, REGION_HEADERS)
    mz_cols = [c for c in raw.columns if MZ.match(str(c))]
    vals = _numeric(raw[mz_cols])
    vals.columns = [MZ.match(str(c)).group("mz") for c in mz_cols]
    region = raw[rc].astype(str).str.strip().str.lower() if rc is not None else pd.Series("section", index=raw.index)
    vals["_s"], vals["_r"] = raw[sc].astype(str).str.strip().values, region.values
    wide = vals.groupby(["_s", "_r"]).mean().unstack("_r")
    wide.columns = [f"{mz} | {r}" for mz, r in wide.columns]
    if wide.shape[1] > MAX_FEATURES:
        v = np.log(wide.where(wide > 0)).var().sort_values(ascending=False)
        notes.append(f"[{name}] {wide.shape[1]} m/z x region features; the {MAX_FEATURES} most variable kept")
        wide = wide[v.index[:MAX_FEATURES]]
    return wide, notes


# =============================================================== spatial (cells / spots)
def recognise_spatial(head: pd.DataFrame) -> str:
    top = {norm(c) for c in head.iloc[0].values}
    if top & CELLTYPE_HEADERS and top & (SAMPLE_HEADERS | set(DS.ID_COLUMNS)):
        return "cells or spots with a cell type / cluster"
    return ""


def spatial_part(text: str) -> str:
    low = text.lower()
    if re.search(r"imc|cytof|hyperion|mibi|codex|phenocycler|proteom", low):
        return "proteomics"
    return "transcriptomics"


def spatial_matrix(raw: pd.DataFrame, name: str = "spatial") -> tuple[pd.DataFrame, list]:
    """per cell / spot -> per sample the share of each cell type (per region when there is one)."""
    sc = _col(raw, SAMPLE_HEADERS | set(DS.ID_COLUMNS))
    tc = _col(raw, CELLTYPE_HEADERS)
    rc = _col(raw, REGION_HEADERS)
    t = pd.DataFrame({"s": raw[sc].astype(str).str.strip(), "t": raw[tc].astype(str).str.strip()})
    t["r"] = raw[rc].astype(str).str.strip().str.lower() if rc is not None else ""
    counts = t.groupby(["s", "r", "t"]).size()
    share = counts / counts.groupby(level=["s", "r"]).transform("sum")
    wide = share.unstack(["r", "t"]).fillna(0.0)
    wide.columns = [f"{ty} | {r}" if r else ty for r, ty in wide.columns]
    n = t.groupby("s").size()
    return wide, [f"[{name}] {len(t)} cells / spots in {len(n)} sample(s) (median {int(n.median())} per sample); "
                  "a feature is the share of the sample's cells (per region) of one type"]


# =============================================================== one dataset from the files of a modality
def build(items, ctx, key: str, feature_label: str, matrix_fn, transform=None, derive=None, info_fn=None):
    """Read every file (matrix_fn(raw) -> samples x features, notes), attach the metadata, and build one
    concentration-type Dataset. transform(samples x features) -> (samples x features, notes) runs on all files
    together (e.g. CPM and gene filtering); derive(dataset) -> samples x indices; info_fn(features) -> feature info."""
    import modalities as R
    mats, notes = [], []
    for it in items:
        raw = ctx.read_full(it["path"], it["sheet"])
        m, n = matrix_fn(raw)
        notes += n
        mats.append((m, it))
    if transform is not None:
        both = pd.concat([m for m, _ in mats], axis=0)
        both, n = transform(both)
        notes += [f"[{key}] {x}" for x in n]
        mats = [(both.loc[both.index.isin(m.index)], it) for m, it in mats]
    parts = []
    for m, it in mats:
        tidy, n = tidy_from_matrix(m, it["study"], ctx.combined, key, it.get("part", ""))
        parts.append(tidy)
        notes += n
    ds = DS.abundance_dataset(key, R.label(key), pd.concat(parts, ignore_index=True), notes, feature_label)
    if info_fn is not None:
        ds.feature_info = info_fn(ds.mat.columns)
    if derive is not None:
        d = derive(ds)
        if d is not None and d.shape[1]:
            ds.derived = d.reindex(ds.md.index)
    return ds
