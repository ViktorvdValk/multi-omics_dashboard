#!/usr/bin/env python3
"""
build_reference.py -- build the PUBLIC_REFERENCE folder from public archives. Run it OUTSIDE myDRE (it downloads);
put the folder it writes on the data drive (Z:) next to the study folders, like any other new data.

    python reference/build_reference.py OUT_FOLDER                     every source in reference/sources.toml
    python reference/build_reference.py OUT_FOLDER --only gut_microbiome
    python reference/build_reference.py OUT_FOLDER --cache DOWNLOADS   reuse files already downloaded there
    python reference/build_reference.py --keys mgnify MGYS00000604     list a study's sample metadata keys (to
                                                                       write its condition / site mapping)

Writes OUT_FOLDER/<modality>/samples.csv, values.csv, sources.csv (format: reference.py) and OUT_FOLDER/BUILD.txt
(what was built, from which files, when). Public data only: nothing of the project goes in or out.

RECIPES (one per kind of source, chosen in sources.toml)
    geo_otu_table    a GEO series' OTU / ASV table with a taxonomy column (e.g. GSE186083)
    geo_metaphlan    a GEO series' MetaPhlAn table, samples described in the series matrix (e.g. GSE221149)
    geo_tar_table    a table inside a GEO series' tar.gz, sample groups from the column names (e.g. GSE239719)
    mgnify           an MGnify study's taxonomic abundance table and its samples' metadata (EMBL-EBI API)
    mwtab            a Metabolomics Workbench analysis (mwTab text: the MS_METABOLITE_DATA block)
    table            a file you downloaded yourself (a paper's supplementary table, Mendeley Data, Zenodo),
                     with its columns named in sources.toml
Only the Python standard library and pandas (and openpyxl for .xlsx) are needed.
"""
from __future__ import annotations

import argparse
import datetime as dt
import gzip
import io
import json
import re
import sys
import tarfile
import tomllib
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
UA = {"User-Agent": "multiomics-dashboard-reference-builder (public data; contact: the dashboard's maintainer)"}
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{acc}/{part}"
MGNIFY = "https://www.ebi.ac.uk/metagenomics/api/v1"
MW = "https://www.metabolomicsworkbench.org/rest/study/analysis_id/{an}/mwtab/txt"
SAMPLE_COLUMNS = ["sample", "cohort", "condition", "site", "person", "body_site", "platform", "accession", "country"]
SOURCE_COLUMNS = ["cohort", "citation", "doi", "accession", "licence", "url", "notes"]


# =============================================================== downloading (with a cache)
class Fetcher:
    def __init__(self, cache: Path | None):
        self.cache = cache
        if cache:
            cache.mkdir(parents=True, exist_ok=True)
        self.log = []

    def get(self, url: str, name: str | None = None) -> bytes:
        name = name or re.sub(r"[^A-Za-z0-9._-]", "_", url.rstrip("/").split("/")[-1])
        if self.cache and (self.cache / name).is_file():
            self.log.append(f"{name}: from the cache")
            return (self.cache / name).read_bytes()
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=120) as r:
            data = r.read()
        if self.cache:
            (self.cache / name).write_bytes(data)
        self.log.append(f"{name}: downloaded from {url}")
        return data

    def json(self, url: str) -> dict:
        req = urllib.request.Request(url, headers={**UA, "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=120) as r:
            return json.loads(r.read().decode("utf-8"))


def geo_url(acc: str, part: str) -> str:
    return GEO.format(stub=acc[:-3] + "nnn", acc=acc, part=part)


def _text(data: bytes, name: str) -> str:
    if name.endswith(".gz") and not name.endswith(".tar.gz"):
        data = gzip.decompress(data)
    return data.decode("utf-8", errors="replace")


def series_matrix(text: str) -> pd.DataFrame:
    """The samples of a GEO series matrix: title, geo_accession and one column per characteristic tag."""
    rows = {}
    chars = []
    for line in text.splitlines():
        if not line.startswith("!Sample_"):
            continue
        key, *vals = line.split("\t")
        vals = [v.strip().strip('"') for v in vals]
        if key == "!Sample_characteristics_ch1":
            chars.append(vals)
        elif key in ("!Sample_title", "!Sample_geo_accession", "!Sample_source_name_ch1"):
            rows[key.replace("!Sample_", "")] = vals
    out = pd.DataFrame(rows)
    for vals in chars:
        tag = next((v.split(":", 1)[0].strip() for v in vals if ":" in v), "")
        if tag:
            out[tag] = [v.split(":", 1)[1].strip() if ":" in v else "" for v in vals]
    return out


# =============================================================== recipes
def _genus_from_lineage(s: str) -> str:
    parts = [p.strip() for p in re.split(r"[;|]", str(s)) if p.strip()]
    for p in reversed(parts):
        if re.match(r"^(D_5__|g__)", p):
            return re.sub(r"^(D_5__|g__)", "", p).strip()
    return ""


def _by_genus(table: pd.DataFrame, genus: pd.Series) -> pd.DataFrame:
    """taxa x samples -> samples x genera (summed; taxa without a genus dropped)."""
    keep = genus.astype(str).str.strip().ne("") & ~genus.astype(str).str.lower().str.startswith(
        ("uncultured", "unclassified", "unknown", "metagenome", "nan"))
    t = table[keep.values].apply(pd.to_numeric, errors="coerce").fillna(0)
    return t.groupby(genus[keep].values).sum().T


def geo_otu_table(src: dict, f: Fetcher):
    """OTU table (first line a comment, '#OTU ID' header, a 'taxonomy' column); columns = sample codes, matched to
    person and site with src['sample_regex'] (groups 'person' and 'code') and src['site_codes']."""
    acc, name = src["accession"], src["file"]
    text = _text(f.get(geo_url(acc, f"suppl/{name}"), name), name)
    lines = [ln for ln in text.splitlines() if not ln.startswith("# ")]
    t = pd.read_csv(io.StringIO("\n".join(lines)), sep="\t", dtype=str)
    t = t.rename(columns={t.columns[0]: "taxon"})
    tax = src.get("taxonomy_column", "taxonomy")
    genus = t[tax].map(_genus_from_lineage)
    vals = _by_genus(t.drop(columns=["taxon", tax]), genus)
    rx = re.compile(src["sample_regex"])
    rows = []
    for col in vals.index:
        m = rx.match(str(col))
        if not m:
            continue
        code = m.group("code")
        rows.append({"sample": f"{acc}_{col}", "person": f"{int(m.group('person'))}",
                     "site": src["site_codes"].get(code, ""), "condition": src["condition"], "_col": col})
    s = pd.DataFrame(rows)
    v = vals.loc[s["_col"]].set_axis(s["sample"].values)
    return s.drop(columns="_col"), v


def geo_metaphlan(src: dict, f: Fetcher):
    """MetaPhlAn table (taxa rows, 'sampleN' columns, species names 'Genus_species'); the samples' person and
    lesion from the series matrix (src['title_regex'] on the title: groups 'person', 'state', 'column'), the
    state mapped with src['site_states']."""
    acc, name = src["accession"], src["file"]
    t = pd.read_csv(io.StringIO(_text(f.get(geo_url(acc, f"suppl/{name}"), name), name)), sep="\t", dtype=str)
    t = t.rename(columns={t.columns[0]: "taxon"})
    genus = t["taxon"].map(lambda s: _genus_from_lineage(s) if ("|" in str(s) or ";" in str(s))
                           else str(s).split("_")[0])
    vals = _by_genus(t.drop(columns=["taxon"]), genus)
    mname = f"{acc}_series_matrix.txt.gz"
    sm = series_matrix(_text(f.get(geo_url(acc, f"matrix/{mname}"), mname), mname))
    rx = re.compile(src["title_regex"])
    rows = []
    for _, r in sm.iterrows():
        m = rx.search(r["title"])
        if not m or m.group("column") not in vals.index:
            continue
        rows.append({"sample": f"{acc}_{m.group('column')}", "person": m.group("person"),
                     "site": src["site_states"].get(m.group("state").strip().lower(), ""),
                     "condition": src["condition"], "accession_gsm": r.get("geo_accession", ""),
                     "_col": m.group("column")})
    s = pd.DataFrame(rows)
    v = vals.loc[s["_col"]].set_axis(s["sample"].values)
    return s.drop(columns=["_col", "accession_gsm"]), v


def geo_tar_table(src: dict, f: Fetcher):
    """A table inside the series' tar.gz (src['member']); taxa rows with a genus column (src['genus_column']);
    sample columns whose letters say the group (src['groups']: prefix -> condition; others left out)."""
    acc, name = src["accession"], src["file"]
    data = f.get(geo_url(acc, f"suppl/{name}"), name)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tar:
        member = tar.getmember(src["member"])
        if not member.isfile():
            raise ValueError(f"{src['member']} is not a file in {name}")
        raw = tar.extractfile(member).read().decode("utf-8", errors="replace")   # read, never extracted to disk
    t = pd.read_csv(io.StringIO(raw), sep="\t", dtype=str)
    gcol = src.get("genus_column", "Genus")
    tax_cols = [c for c in t.columns if c in ("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")]
    vals = _by_genus(t.drop(columns=tax_cols), t[gcol].astype(str).str.replace(r"^g__", "", regex=True))
    rows = []
    for col in vals.index:
        m = re.match(r"^([A-Za-z]+)(\d+)$", str(col))
        if not m or m.group(1) not in src["groups"]:
            continue
        rows.append({"sample": f"{acc}_{col}", "person": col, "site": src.get("site", ""),
                     "condition": src["groups"][m.group(1)], "_col": col})
    s = pd.DataFrame(rows)
    v = vals.loc[s["_col"]].set_axis(s["sample"].values)
    return s.drop(columns="_col"), v


def mgnify_keys(study: str, f: Fetcher, pages: int = 3) -> pd.DataFrame:
    """The sample metadata keys of an MGnify study and their values (to write its mapping)."""
    rows, url = [], f"{MGNIFY}/studies/{study}/samples?page_size=100"
    for _ in range(pages):
        if not url:
            break
        js = f.json(url)
        for s in js.get("data", []):
            for kv in s.get("attributes", {}).get("sample-metadata", []):
                rows.append({"key": kv.get("key"), "value": kv.get("value")})
        url = js.get("links", {}).get("next")
    d = pd.DataFrame(rows)
    return d.groupby("key")["value"].agg(lambda v: "; ".join(sorted(set(map(str, v)))[:12])).reset_index() \
        if len(d) else d


def mgnify(src: dict, f: Fetcher):
    """An MGnify study: its taxonomic abundance table (the download whose label matches src['download'], default
    'Taxonomic assignments SSU'; lineages x runs) and its samples' metadata (condition from src['condition_key']
    with src['condition_map'], site likewise, person from src['person_key'] or the sample). Runs whose sample has
    no mapped condition are left out."""
    study = src["accession"]
    js = f.json(f"{MGNIFY}/studies/{study}/downloads?page_size=100")
    want = src.get("download", "Taxonomic assignments SSU").lower()
    hits = [d for d in js.get("data", []) if want in json.dumps(d.get("attributes", {})).lower()
            and str(d.get("attributes", {}).get("file-format", {}).get("extension", "")).lower() in ("tsv", "csv")]
    if not hits:
        raise ValueError(f"{study}: no download labelled '{want}'")
    hits.sort(key=lambda d: str(d.get("relationships", {}).get("pipeline", {}).get("data", {}).get("id", "")))
    link = hits[-1]["links"]["self"]
    t = pd.read_csv(io.BytesIO(f.get(link, f"{study}_{link.split('/')[-1]}")), sep="\t", dtype=str)
    t = t.rename(columns={t.columns[0]: "lineage"})
    t = t.drop(columns=[c for c in t.columns if c.lower() in ("taxid", "kingdom")], errors="ignore")
    vals = _by_genus(t.drop(columns=["lineage"]), t["lineage"].map(_genus_from_lineage))
    # samples and their runs
    rows, url = [], f"{MGNIFY}/studies/{study}/samples?page_size=100"
    while url:
        page = f.json(url)
        for s in page.get("data", []):
            meta = {kv.get("key"): str(kv.get("value", "")) for kv in s.get("attributes", {}).get("sample-metadata", [])}
            cond = src.get("condition_map", {}).get(meta.get(src.get("condition_key", ""), "").strip().lower())
            if not cond:
                continue
            site = src.get("site_map", {}).get(meta.get(src.get("site_key", ""), "").strip().lower(),
                                               src.get("site", ""))
            runs = f.json(f"{MGNIFY}/samples/{s['id']}/runs?page_size=100")
            for r in runs.get("data", []):
                if r["id"] in vals.index:
                    rows.append({"sample": r["id"], "person": meta.get(src.get("person_key", ""), s["id"]),
                                 "site": site, "condition": cond,
                                 "body_site": meta.get(src.get("body_site_key", ""), "")})
        url = page.get("links", {}).get("next")
    s = pd.DataFrame(rows)
    if s.empty:
        raise ValueError(f"{study}: no run with a mapped condition (see --keys mgnify {study})")
    return s, vals.loc[s["sample"]].set_axis(s["sample"].values)


def parse_mwtab(text: str, factor: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(samples: sample, condition; values: samples x metabolites) from the MS_METABOLITE_DATA block of an mwTab
    text. The condition is the factor `factor` (e.g. 'Disease') of each sample in the block's Factors line."""
    block, inside = [], False
    for line in text.splitlines():
        if line.startswith("MS_METABOLITE_DATA_START"):
            inside = True
            continue
        if line.startswith("MS_METABOLITE_DATA_END"):
            break
        if inside:
            block.append(line.rstrip("\n").split("\t"))
    if len(block) < 3 or block[0][0] != "Samples" or block[1][0] != "Factors":
        raise ValueError("no MS_METABOLITE_DATA block with Samples and Factors lines")
    names, factors = block[0][1:], block[1][1:]
    cond = []
    for fx in factors:
        parts = dict(p.split(":", 1) for p in re.split(r"\s*\|\s*", fx) if ":" in p)
        cond.append(parts.get(factor, "").strip())
    vals = pd.DataFrame({r[0]: pd.to_numeric(pd.Series(r[1:len(names) + 1]), errors="coerce").values
                         for r in block[2:] if r and r[0]}, index=names)
    samples = pd.DataFrame({"sample": names, "condition": cond})
    return samples, vals


def mwtab(src: dict, f: Fetcher):
    an = src["analysis"]
    text = _text(f.get(MW.format(an=an), f"{an}_mwtab.txt"), "x.txt")
    s, v = parse_mwtab(text, src.get("factor", "Disease"))
    s["condition"] = s["condition"].map(lambda c: src.get("condition_map", {}).get(c.strip().lower(), c))
    drop = {x.lower() for x in src.get("drop_conditions", ["qc", "pooled qc", "blank"])}
    keep = ~s["condition"].str.lower().isin(drop) & s["condition"].ne("")
    s, v = s[keep].copy(), v.loc[s.loc[keep, "sample"]]
    s["sample"] = f"{an}_" + s["sample"]
    s["person"] = s["sample"]
    s["site"] = src.get("site", "plasma")
    return s, v.set_axis(s["sample"].values)


def table(src: dict, f: Fetcher):
    """A file of your own download (src['file'], relative to sources.toml or absolute; .csv / .tsv / .xlsx with
    src['sheet']): one row per sample, column src['sample_column'], features = the columns matching
    src['feature_regex'] (or all others); condition / site / person from a column (src['condition_column'] ...)
    or one value for all (src['condition'] ...), mapped with src['condition_map'] / src['site_map']."""
    path = Path(src["file"])
    path = path if path.is_absolute() else (Path(src["_dir"]) / path)
    if path.suffix.lower() in (".xlsx", ".xls"):
        d = pd.read_excel(path, sheet_name=src.get("sheet", 0), dtype=str)
    else:
        d = pd.read_csv(path, sep="\t" if path.suffix.lower() in (".tsv", ".txt") else ",", dtype=str)
    f.log.append(f"{path.name}: local file")
    if src.get("transpose"):
        d = d.set_index(d.columns[0]).T.reset_index().rename(columns={"index": src.get("sample_column", "sample")})
    sc = src.get("sample_column", "sample")
    meta_cols = {sc} | {src.get(k) for k in ("condition_column", "site_column", "person_column") if src.get(k)}
    rx = re.compile(src["feature_regex"]) if src.get("feature_regex") else None
    feats = [c for c in d.columns if c not in meta_cols and (rx.search(str(c)) if rx else True)]

    def col_or(name_key, value_key, mapping_key):
        raw = d[src[name_key]] if src.get(name_key) else pd.Series(src.get(value_key, ""), index=d.index)
        mp = src.get(mapping_key, {})
        return raw.astype(str).map(lambda x: mp.get(x.strip().lower(), x.strip()))

    s = pd.DataFrame({"sample": src["cohort"].split()[0] + "_" + d[sc].astype(str),
                      "condition": col_or("condition_column", "condition", "condition_map"),
                      "site": col_or("site_column", "site", "site_map"),
                      "person": d[src["person_column"]].astype(str) if src.get("person_column") else d[sc].astype(str)})
    v = d[feats].apply(lambda c: pd.to_numeric(c.astype(str).str.replace(",", ".", regex=False), errors="coerce"))
    v.index = s["sample"].values
    keep = s["condition"].ne("") & ~s["condition"].str.lower().isin({x.lower() for x in src.get("drop_conditions", [])})
    return s[keep.values], v[keep.values]


RECIPES = {"geo_otu_table": geo_otu_table, "geo_metaphlan": geo_metaphlan, "geo_tar_table": geo_tar_table,
           "mgnify": mgnify, "mwtab": mwtab, "table": table}


# =============================================================== build
def build(out: Path, sources: list, cache: Path | None = None, only=None) -> dict:
    f = Fetcher(cache)
    per_mod: dict = {}
    report = []
    for src in sources:
        mod = src["modality"]
        if only and mod not in only:
            continue
        try:
            s, v = RECIPES[src["recipe"]](src, f)
        except Exception as e:                     # one source failing does not stop the others
            report.append(f"FAILED {src['cohort']} ({src['recipe']}): {e}")
            continue
        s = s.copy()
        s["cohort"] = src["cohort"]
        for c in ("platform", "country", "body_site"):
            if c not in s or s[c].eq("").all():
                s[c] = src.get(c, "")
        s["accession"] = src.get("accession", src.get("analysis", ""))
        s = s[[c for c in SAMPLE_COLUMNS]]
        v = v.loc[s["sample"].values]
        v.index.name = "sample"
        m = per_mod.setdefault(mod, {"samples": [], "values": [], "sources": []})
        m["samples"].append(s)
        m["values"].append(v)
        m["sources"].append({c: src.get(c, "") for c in SOURCE_COLUMNS} | {"accession": s["accession"].iloc[0]
                                                                           if len(s) else ""})
        report.append(f"{mod}: {src['cohort']}: {len(s)} samples, {s['person'].nunique()} persons, "
                      f"{v.shape[1]} features; " + ", ".join(f"{k} {n}" for k, n in
                                                            s.groupby(['condition', 'site']).size().items()))
    for mod, m in per_mod.items():
        d = out / mod
        d.mkdir(parents=True, exist_ok=True)
        pd.concat(m["samples"], ignore_index=True).to_csv(d / "samples.csv", index=False)
        vals = pd.concat(m["values"], sort=True)
        if mod.endswith("microbiome"):
            vals = vals.fillna(0)                  # a genus not in a cohort's table was not detected there
        vals.to_csv(d / "values.csv")
        pd.DataFrame(m["sources"], columns=SOURCE_COLUMNS).to_csv(d / "sources.csv", index=False)
    stamp = dt.datetime.now().isoformat(timespec="seconds")
    (out / "BUILD.txt").write_text(f"Built {stamp} by reference/build_reference.py (public data only).\n\n"
                                   + "\n".join(report) + "\n\nFiles:\n" + "\n".join(f.log) + "\n", encoding="utf-8")
    return {"report": report, "files": f.log}


def load_sources(path: Path) -> list:
    with open(path, "rb") as fh:
        cfg = tomllib.load(fh)
    out = []
    for s in cfg.get("source", []):
        if s.get("enabled", True):
            out.append({**s, "_dir": str(path.parent)})
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out", nargs="?", help="folder to write (PUBLIC_REFERENCE)")
    ap.add_argument("--sources", default=str(HERE / "sources.toml"))
    ap.add_argument("--cache", help="folder for downloads (reused when the file is there)")
    ap.add_argument("--only", help="modalities, comma-separated")
    ap.add_argument("--keys", nargs=2, metavar=("ARCHIVE", "STUDY"), help="list a study's sample metadata keys")
    a = ap.parse_args(argv)
    if a.keys:
        if a.keys[0] != "mgnify":
            ap.error("--keys knows: mgnify")
        print(mgnify_keys(a.keys[1], Fetcher(None)).to_string(index=False))
        return
    if not a.out:
        ap.error("give the folder to write")
    res = build(Path(a.out), load_sources(Path(a.sources)), Path(a.cache) if a.cache else None,
                set(a.only.split(",")) if a.only else None)
    print("\n".join(res["report"]))


if __name__ == "__main__":
    sys.exit(main())
