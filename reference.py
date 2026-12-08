"""
reference.py -- position the project's data in open research data, with batch effects kept out.

WHERE     A folder PUBLIC_REFERENCE on the data drive (next to the CHDR study folders), one subfolder per modality:
              PUBLIC_REFERENCE/skin_microbiome/   genus-level counts or relative abundances
              PUBLIC_REFERENCE/gut_microbiome/
              PUBLIC_REFERENCE/ceramides/         stratum corneum ceramides (species or classes)
              PUBLIC_REFERENCE/metabolites/       plasma or serum metabolites (any unit)
          each with three files:
              samples.csv   sample, cohort, condition, site, person, body_site, platform, accession, country
              values.csv    sample + one column per feature (genus, ceramide, metabolite)
              sources.csv   cohort, citation, doi, accession, licence, url, notes
          It is built OUTSIDE myDRE from public archives by reference/build_reference.py (see reference/README.md)
          and put on the drive like any other new data. It holds public data only; the dashboard reads it where it
          is and writes nothing.

BATCH     Every public cohort is its own batch: other lab, sampling, extraction, primers or column, sequencer or
          mass spectrometer, bioinformatics, units. A value of one cohort can therefore not be compared with a value
          of another. What can be compared is a difference WITHIN a cohort: patients against that cohort's own
          healthy controls, or lesional against non-lesional skin of the same persons. The positioning therefore
          works on within-cohort contrasts, and the project's studies are treated as cohorts in the same way (a
          study without its own healthy volunteers, like 2230, takes part through its within-patient contrast).
              effects      standardised effect per cohort and feature (Hedges' g, unpaired; d_z, paired), with
                           95% CI; public cohorts pooled with a random-effects model (DerSimonian-Laird, I²)
              anchored     every sample as a percentile of its own cohort's controls (healthy volunteers; where a
                           cohort has none, the non-lesional skin of its patients): 50 = like the cohort's controls
              similarity   rank correlation of the effect profiles of two cohorts over their shared features
              ordination   PCA of all cohorts as measured (shows the batch), centred on each cohort's own controls,
                           or ComBat (only where every cohort holds every condition; batch.py)
SCALES    microbiome: centred log-ratio over the genera shared with the project's data (zeros: half the smallest
          share of the sample); ceramides: centred log-ratio of the class shares; metabolites: ln of each metabolite
          on its own (units differ between cohorts; the within-cohort effects are unit-free).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm, percentileofscore

import batch as B
import study_config as SC

FOLDER = "PUBLIC_REFERENCE"
MODALITIES = {"skin_microbiome": ("skin",), "gut_microbiome": ("gut",), "ceramides": ("ceramides",),
              "metabolites": ("energy", "metabolomics")}
KIND = {"skin_microbiome": "microbiome", "gut_microbiome": "microbiome", "ceramides": "ceramides",
        "metabolites": "metabolites"}
SAMPLE_COLUMNS = ["sample", "cohort", "condition", "site", "person", "body_site", "platform", "accession", "country"]
SOURCE_COLUMNS = ["cohort", "citation", "doi", "accession", "licence", "url", "notes"]
HEALTHY = "healthy"
CONTROL_SITES = ("healthy", "non-lesional")         # where healthy volunteers' skin is sampled
MIN_PERSONS = 3                                     # per group of a contrast
MIN_ANCHOR = 5                                      # controls needed to anchor percentiles
MIN_SHARED = 5                                      # features shared by two cohorts for a similarity
MIN_PRESENT_ORD = 0.2                               # a feature enters an ordination when measured in this share
PREVALENCE = 0.05                                   # a genus counts as measured in a data set from this share
OURS = "this project"

GENUS_SYNONYMS = {"propionibacterium": "Cutibacterium", "cutibacterium": "Cutibacterium",
                  "ruminococcus2": "Ruminococcus", "[ruminococcus]": "Ruminococcus",
                  "clostridium_sensu_stricto": "Clostridium", "clostridium sensu stricto 1": "Clostridium",
                  "escherichia-shigella": "Escherichia", "escherichia/shigella": "Escherichia",
                  "shigella": "Escherichia", "lactobacillus": "Lactobacillus", "faecalibacterium": "Faecalibacterium"}
METABOLITE_SYNONYMS = {"succinic acid": "succinate", "fumaric acid": "fumarate", "malic acid": "malate",
                       "l-malic acid": "malate", "citric acid": "citrate", "isocitric acid": "isocitrate",
                       "cis-aconitic acid": "cis-aconitate", "aconitic acid": "aconitate",
                       "alpha-ketoglutarate": "2-oxoglutarate", "alpha-ketoglutaric acid": "2-oxoglutarate",
                       "oxoglutaric acid": "2-oxoglutarate", "2-ketoglutarate": "2-oxoglutarate",
                       "a-ketoglutarate": "2-oxoglutarate", "akg": "2-oxoglutarate", "lactic acid": "lactate",
                       "l-lactic acid": "lactate", "pyruvic acid": "pyruvate", "glutamic acid": "glutamate",
                       "l-glutamic acid": "glutamate", "glutamine": "glutamine", "l-glutamine": "glutamine"}
SITE_SYNONYMS = {"lesion": "lesional", "ls": "lesional", "l": "lesional", "involved": "lesional",
                 "non-lesional": "non-lesional", "nonlesional": "non-lesional", "non_lesional": "non-lesional",
                 "nl": "non-lesional", "uninvolved": "non-lesional", "contralateral": "non-lesional",
                 "perilesional": "lesional", "healthy": "healthy", "control": "healthy", "normal": "healthy",
                 "stool": "gut", "feces": "gut", "faeces": "gut", "fecal": "gut", "faecal": "gut", "gut": "gut",
                 "plasma": "blood", "serum": "blood", "blood": "blood"}
CONDITION_SYNONYMS = {"healthy": HEALTHY, "healthy control": HEALTHY, "healthy controls": HEALTHY, "control": HEALTHY,
                      "controls": HEALTHY, "hc": HEALTHY, "hv": HEALTHY, "normal": HEALTHY,
                      "healthy volunteer": HEALTHY, "healthy volunteers": HEALTHY, "pso": "psoriasis",
                      "psoriasis vulgaris": "psoriasis", "plaque psoriasis": "psoriasis",
                      "cutaneous t-cell lymphoma": "MF", "cutaneous t cell lymphoma": "MF"}


@dataclass
class Reference:
    modality: str
    samples: pd.DataFrame                     # index: sample
    values: pd.DataFrame                      # samples x harmonised features (non-negative)
    sources: pd.DataFrame
    notes: list = field(default_factory=list)


# =============================================================== names
def genus_of(name) -> str | None:
    """Genus of a taxon name: 'g__Staphylococcus', 'Staphylococcus aureus', 'D_5__Corynebacterium 1', a SILVA or
    Greengenes lineage (its genus part). None for unclassified."""
    s = str(name).strip()
    if ";" in s or "|" in s:
        parts = [p.strip() for p in re.split(r"[;|]", s) if p.strip()]
        gen = [p for p in parts if re.match(r"^(g__|D_5__|genus__)", p)]
        s = gen[-1] if gen else (parts[-1] if parts else "")
    s = re.sub(r"^(g__|s__|D_\d__|genus__)", "", s).strip()
    s = re.sub(r"^\[([^\]]+)\]", r"\1", s)                             # '[Ruminococcus] torques' -> 'Ruminococcus'
    s = re.sub(r"\s+\d+$", "", s)                                     # 'Corynebacterium 1' -> 'Corynebacterium'
    first = re.split(r"[\s_]", s)[0] if s else ""                     # 'Prevotella_9', 'Escherichia_Shigella'
    if first.lower().endswith(("aceae", "ales", "ia_group")):         # 'Lachnospiraceae_NK4A136_group': a family
        return None
    low = first.lower()
    if not first or low in ("", "unclassified", "unknown", "uncultured", "unassigned", "other", "na", "nan") \
            or low.startswith(("uncultured", "unclassified", "metagenome")):
        return None
    low_full = s.lower()
    if low_full in GENUS_SYNONYMS:
        return GENUS_SYNONYMS[low_full]
    return GENUS_SYNONYMS.get(low, first[:1].upper() + first[1:])


def to_genus(mat: pd.DataFrame) -> pd.DataFrame:
    """Columns summed per genus (unclassified columns dropped)."""
    genus = pd.Series({c: genus_of(c) for c in mat.columns})
    keep = genus.dropna()
    if keep.empty:
        return pd.DataFrame(index=mat.index)
    return mat[keep.index].T.groupby(keep.values).sum().T


def metabolite_name(name) -> str:
    s = re.sub(r"\s+", " ", str(name).strip().lower())
    return METABOLITE_SYNONYMS.get(s, s)


def ceramide_class(name) -> str | None:
    import ceramide_loader as CL
    c = CL.parse_ceramide(name)["cer_class"]
    if c != "unknown":
        return c
    m = re.search(r"(?:^|[\[\(\s_])((?:EO|N|A|O)(?:dS|DS|SD|S|P|H|T))(?:$|[\]\)\s_])",
                  re.sub(r"^\s*cer(amide)?s?\b", "", str(name).strip(), flags=re.I))
    cc = CL._canonical_class(m.group(1)) if m else None
    return (cc[0] + cc[1]) if cc else None


def to_classes(mat: pd.DataFrame) -> pd.DataFrame:
    cls = pd.Series({c: ceramide_class(c) for c in mat.columns}).dropna()
    if cls.empty:
        return pd.DataFrame(index=mat.index)
    return mat[cls.index].T.groupby(cls.values).sum().T


def condition_of(label) -> str | None:
    s = re.sub(r"\s+", " ", str(label).strip().lower())
    if not s or s in ("nan", "none"):
        return None
    if s in CONDITION_SYNONYMS:
        return CONDITION_SYNONYMS[s]
    return SC.disease_of(s) or str(label).strip()


def site_of(label) -> str:
    s = re.sub(r"\s+", " ", str(label).strip().lower())
    return SITE_SYNONYMS.get(s, s)


def harmonise(values: pd.DataFrame, modality: str) -> pd.DataFrame:
    kind = KIND[modality]
    v = values.apply(pd.to_numeric, errors="coerce")
    if kind == "microbiome":
        return to_genus(v.fillna(0).clip(lower=0))
    if kind == "ceramides":
        return to_classes(v.fillna(0).clip(lower=0))
    v.columns = [metabolite_name(c) for c in v.columns]
    return v.T.groupby(level=0).mean().T


# =============================================================== loading
def find(drive) -> Path | None:
    """The PUBLIC_REFERENCE folder on the drive (case does not matter), or None."""
    if not drive:
        return None
    root = Path(str(drive))
    if not root.is_dir():
        return None
    for p in root.iterdir():
        if p.is_dir() and p.name.lower() == FOLDER.lower():
            return p
    return None


def available(folder: Path | None) -> list:
    if folder is None:
        return []
    return [m for m in MODALITIES if (folder / m / "samples.csv").is_file()]


def _read(path: Path) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)


def check(samples: pd.DataFrame, values: pd.DataFrame, sources: pd.DataFrame) -> list:
    """What breaks the format (empty: nothing)."""
    problems = []
    for c in ("sample", "cohort", "condition"):
        if c not in samples.columns:
            problems.append(f"samples.csv has no column '{c}'")
    if "sample" not in values.columns:
        problems.append("values.csv has no column 'sample'")
    if problems:
        return problems
    if not samples["sample"].is_unique:
        problems.append("samples.csv: sample ids are not unique")
    missing = set(values["sample"]) - set(samples["sample"])
    if missing:
        problems.append(f"values.csv: {len(missing)} sample(s) not in samples.csv")
    cohorts = set(samples["cohort"])
    if "cohort" not in sources.columns:
        problems.append("sources.csv has no column 'cohort'")
    else:
        without = cohorts - set(sources["cohort"])
        if without:
            problems.append(f"sources.csv: no source for cohort(s) {', '.join(sorted(without))}")
    return problems


def load(folder: Path, modality: str) -> Reference | None:
    """The reference of one modality, harmonised; None when there is none."""
    sub = folder / modality if folder is not None else None
    if sub is None or not (sub / "samples.csv").is_file():
        return None
    vfile = next((sub / n for n in ("values.csv", "values.tsv") if (sub / n).is_file()), None)
    samples = _read(sub / "samples.csv")
    values = _read(vfile) if vfile else pd.DataFrame(columns=["sample"])
    sources = _read(sub / "sources.csv") if (sub / "sources.csv").is_file() else pd.DataFrame(columns=SOURCE_COLUMNS)
    notes = check(samples, values, sources)
    if any("has no column" in n for n in notes):
        return Reference(modality, pd.DataFrame(), pd.DataFrame(), sources, notes)
    for c in SAMPLE_COLUMNS:
        if c not in samples.columns:
            samples[c] = ""
    samples = samples.drop_duplicates("sample").set_index("sample")
    samples["condition"] = samples["condition"].map(condition_of)
    samples["site"] = samples["site"].map(site_of)
    samples.loc[samples["condition"].eq(HEALTHY) & samples["site"].eq(""), "site"] = "healthy"
    samples["person"] = samples["person"].where(samples["person"].ne(""), samples.index.to_series())
    samples["person"] = samples["cohort"] + "|" + samples["person"]
    vals = values.drop_duplicates("sample").set_index("sample")
    vals = harmonise(vals, modality).reindex(samples.index)
    keep = vals.notna().any(axis=1) & samples["condition"].notna()
    dropped = int((~keep).sum())
    if dropped:
        notes.append(f"{dropped} sample(s) without values or condition left out")
    return Reference(modality, samples[keep], vals[keep], sources, notes)


# =============================================================== the project's data in the same form
def ours(ds, modality: str, baseline_only: bool = True) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(samples, values) of a loaded Dataset in the reference's form: cohort 'CHDR <study>', condition the disease
    (or healthy), site, person (study + patient: one person in two studies counts twice, on different occasions)."""
    md = ds.md
    if baseline_only:
        import crossdisease as CD
        md = md[CD._baseline(md)]
    samples = samples_from_md(md, prefix="CHDR ")
    return samples, harmonise(ds.mat.loc[samples.index], modality)


def samples_from_md(md: pd.DataFrame, prefix: str = "") -> pd.DataFrame:
    """The project's metadata as cohort samples: cohort = study, condition = disease (or healthy), site, person
    (study + patient). Samples without a known condition are left out."""
    group = md["group"].astype(str)
    cond = group.map(lambda g: HEALTHY if g.strip().lower() == HEALTHY else SC.disease_of(g))
    samples = pd.DataFrame({
        "cohort": prefix + md["study"].astype(str), "condition": cond,
        "site": md["site"].astype(str).map(site_of),
        "person": md["study"].astype(str) + "|" + md["patient"].astype(str),
        "body_site": md["skin_type"].astype(str) if "skin_type" in md else "",
        "platform": "", "accession": "", "country": "", "ours": True}, index=md.index)
    return samples[samples["condition"].notna()]


# =============================================================== one scale for all cohorts
def shared_features(our_vals: pd.DataFrame, ref_vals: pd.DataFrame, modality: str) -> list:
    """Features measured in both (microbiome: present in at least PREVALENCE of the samples of each)."""
    if KIND[modality] == "microbiome":
        a = (our_vals > 0).mean() >= PREVALENCE
        b = (ref_vals > 0).mean() >= PREVALENCE
        return sorted(set(a[a].index) & set(b[b].index))
    a, b = our_vals.notna().mean() > 0, ref_vals.notna().mean() > 0
    return sorted(set(a[a].index) & set(b[b].index))


def scale(values: pd.DataFrame, modality: str, features: list) -> pd.DataFrame:
    """The positioning scale (see SCALES above) over `features`."""
    v = values.reindex(columns=features).astype(float)
    if KIND[modality] == "metabolites":
        return np.log(v.where(v > 0))
    v = v.fillna(0).clip(lower=0)
    total = v.sum(axis=1).replace(0, np.nan)
    share = v.div(total, axis=0)
    floor = share.where(share > 0).min(axis=1) / 2
    share = share.mask(share.eq(0), floor, axis=0)
    ln = np.log(share)
    return ln.sub(ln.mean(axis=1), axis=0)


def combined(ds, ref: Reference, baseline_only: bool = True) -> tuple[pd.DataFrame, pd.DataFrame, list]:
    """(samples, values on the positioning scale, shared features) of the project's data and the reference."""
    s1, v1 = ours(ds, ref.modality, baseline_only)
    feats = shared_features(v1, ref.values, ref.modality)
    s2 = ref.samples.assign(ours=False)
    samples = pd.concat([s1, s2[s1.columns]])
    samples.index = pd.Index([f"ours:{i}" for i in s1.index] + [f"ref:{i}" for i in s2.index])
    if not feats:
        return samples, pd.DataFrame(index=samples.index), []
    x = pd.concat([scale(v1, ref.modality, feats), scale(ref.values, ref.modality, feats)])
    x.index = samples.index
    return samples, x, feats


# =============================================================== contrasts within a cohort
CONTRASTS = {"lesional vs healthy controls": ("unpaired", "lesional"),
             "non-lesional vs healthy controls": ("unpaired", "non-lesional"),
             "lesional vs non-lesional (same person)": ("paired", None),
             "patients vs healthy controls": ("unpaired", None)}


def contrasts_for(samples: pd.DataFrame) -> list:
    sites = set(samples["site"])
    out = []
    if "lesional" in sites:
        out.append("lesional vs healthy controls")
        if "non-lesional" in sites:
            out += ["lesional vs non-lesional (same person)", "non-lesional vs healthy controls"]
    else:
        out.append("patients vs healthy controls")
    return out


def _person_means(x: pd.DataFrame, samples: pd.DataFrame, mask: pd.Series) -> pd.DataFrame:
    return x[mask].groupby(samples.loc[mask, "person"].values).mean()


def _groups(samples: pd.DataFrame, contrast: str, cohort: str, condition: str):
    """(group a mask, group b mask, paired) of one cohort and condition."""
    kind, psite = CONTRASTS[contrast]
    inc = samples["cohort"].eq(cohort)
    pat = inc & samples["condition"].eq(condition)
    if kind == "paired":
        return pat & samples["site"].eq("lesional"), pat & samples["site"].eq("non-lesional"), True
    hv = inc & samples["condition"].eq(HEALTHY)
    if psite is None:                                          # one compartment (gut, blood)
        return pat, hv, False
    return pat & samples["site"].eq(psite), hv & samples["site"].isin(CONTROL_SITES), False


def hedges_g(a: np.ndarray, b: np.ndarray) -> tuple[float, float]:
    na, nb = len(a), len(b)
    sp = np.sqrt(((na - 1) * np.var(a, ddof=1) + (nb - 1) * np.var(b, ddof=1)) / (na + nb - 2))
    if not sp > 0:
        return np.nan, np.nan
    j = 1 - 3 / (4 * (na + nb) - 9)
    g = j * (np.mean(a) - np.mean(b)) / sp
    return float(g), float(np.sqrt((na + nb) / (na * nb) + g ** 2 / (2 * (na + nb))))


def d_z(d: np.ndarray) -> tuple[float, float]:
    n = len(d)
    sd = np.std(d, ddof=1)
    if not sd > 0:
        return np.nan, np.nan
    j = 1 - 3 / (4 * (n - 1) - 1)
    g = j * np.mean(d) / sd
    return float(g), float(np.sqrt(1 / n + g ** 2 / (2 * n)))


def effects(samples: pd.DataFrame, x: pd.DataFrame, contrast: str, conditions=None) -> pd.DataFrame:
    """Per cohort, condition and feature: the within-cohort effect (g with 95% CI) and the raw difference on the
    positioning scale. Rows: cohort, condition, ours, feature, n a, n b, paired, g, se, lo, hi, difference."""
    rows = []
    conds = sorted(set(samples["condition"].dropna()) - {HEALTHY}) if conditions is None else list(conditions)
    for cohort in sorted(samples["cohort"].unique()):
        own = bool(samples.loc[samples["cohort"].eq(cohort), "ours"].iloc[0])
        for cond in conds:
            a_m, b_m, paired = _groups(samples, contrast, cohort, cond)
            if a_m.sum() == 0 or b_m.sum() == 0:
                continue
            A, Bm = _person_means(x, samples, a_m), _person_means(x, samples, b_m)
            if paired:
                both = A.index.intersection(Bm.index)
                A, Bm = A.loc[both], Bm.loc[both]
            if min(len(A), len(Bm)) < MIN_PERSONS:
                continue
            for f in x.columns:
                if paired:
                    d = (A[f] - Bm[f]).dropna().to_numpy()
                    if len(d) < MIN_PERSONS:
                        continue
                    g, se = d_z(d)
                    na = nb = len(d)
                    diff = float(np.median(d))
                else:
                    a, b = A[f].dropna().to_numpy(), Bm[f].dropna().to_numpy()
                    if len(a) < MIN_PERSONS or len(b) < MIN_PERSONS:
                        continue
                    g, se = hedges_g(a, b)
                    na, nb = len(a), len(b)
                    diff = float(np.median(a) - np.median(b))
                if pd.isna(g):
                    continue
                rows.append({"cohort": cohort, "condition": cond, "ours": own, "feature": f, "n a": na, "n b": nb,
                             "paired": paired, "g": g, "se": se, "lo": g - 1.96 * se, "hi": g + 1.96 * se,
                             "difference": diff})
    cols = ["cohort", "condition", "ours", "feature", "n a", "n b", "paired", "g", "se", "lo", "hi", "difference"]
    return pd.DataFrame(rows, columns=cols)


def pool(eff: pd.DataFrame) -> pd.DataFrame:
    """Random-effects pool (DerSimonian-Laird) of the PUBLIC cohorts per condition and feature: g, se, lo, hi,
    I² (share of the spread that is heterogeneity between cohorts), k cohorts."""
    rows = []
    pub = eff[~eff["ours"].astype(bool)]
    for (cond, f), g in pub.groupby(["condition", "feature"]):
        y, v = g["g"].to_numpy(), g["se"].to_numpy() ** 2
        w = 1 / v
        fixed = np.sum(w * y) / np.sum(w)
        q = float(np.sum(w * (y - fixed) ** 2))
        k = len(y)
        c = np.sum(w) - np.sum(w ** 2) / np.sum(w)
        tau2 = max(0.0, (q - (k - 1)) / c) if k > 1 and c > 0 else 0.0
        ws = 1 / (v + tau2)
        est = float(np.sum(ws * y) / np.sum(ws))
        se = float(np.sqrt(1 / np.sum(ws)))
        i2 = max(0.0, (q - (k - 1)) / q) if k > 1 and q > 0 else 0.0
        rows.append({"condition": cond, "feature": f, "k": k, "g": est, "se": se, "lo": est - 1.96 * se,
                     "hi": est + 1.96 * se, "I2": i2, "p": float(2 * norm.sf(abs(est / se)))})
    return pd.DataFrame(rows, columns=["condition", "feature", "k", "g", "se", "lo", "hi", "I2", "p"])


def position(eff: pd.DataFrame, pooled: pd.DataFrame) -> pd.DataFrame:
    """Per project cohort, condition and feature: its effect against the public pool, and whether it lies inside
    the pool's 95% prediction band (g ± 1.96 sqrt(se² + spread)), in the same direction, or outside."""
    ours_ = eff[eff["ours"].astype(bool)]
    if ours_.empty or pooled.empty:
        return pd.DataFrame(columns=["cohort", "condition", "feature", "g", "public g", "public k", "verdict"])
    m = ours_.merge(pooled, on=["condition", "feature"], suffixes=("", " public"))
    rows = []
    for _, r in m.iterrows():
        same = np.sign(r["g"]) == np.sign(r["g public"])
        band = 1.96 * np.sqrt(r["se public"] ** 2 + r["se"] ** 2)
        inside = abs(r["g"] - r["g public"]) <= band
        verdict = ("as in public data" if inside else "same direction, stronger" if same and abs(r["g"]) >
                   abs(r["g public"]) else "same direction, weaker" if same else "opposite to public data")
        rows.append({"cohort": r["cohort"], "condition": r["condition"], "feature": r["feature"], "g": r["g"],
                     "public g": r["g public"], "public k": int(r["k"]), "I2": r["I2"], "verdict": verdict})
    return pd.DataFrame(rows)


# =============================================================== anchored percentiles
def anchors(samples: pd.DataFrame, contrast: str | None = None) -> dict:
    """Per cohort the samples its percentiles are anchored on, and what they are: its healthy controls (at the
    control sites for skin), else its patients' non-lesional skin; cohorts with neither get none."""
    out = {}
    for cohort in samples["cohort"].unique():
        inc = samples["cohort"].eq(cohort)
        hv = inc & samples["condition"].eq(HEALTHY)
        if samples.loc[inc, "site"].isin(("lesional", "non-lesional")).any():
            hv &= samples["site"].isin(CONTROL_SITES)
        if samples.loc[hv, "person"].nunique() >= MIN_ANCHOR:
            out[cohort] = (hv, "own healthy controls")
            continue
        nl = inc & samples["condition"].ne(HEALTHY) & samples["site"].eq("non-lesional")
        if samples.loc[nl, "person"].nunique() >= MIN_ANCHOR:
            out[cohort] = (nl, "own patients' non-lesional skin")
    return out


def anchored(samples: pd.DataFrame, x: pd.DataFrame, feature: str) -> pd.DataFrame:
    """Every sample's value of `feature` as a percentile (0-100) of its own cohort's anchor (one value per anchor
    person). Rows: sample, cohort, condition, site, ours, percentile, anchor."""
    rows = []
    for cohort, (mask, what) in anchors(samples).items():
        ref = x.loc[mask, feature].groupby(samples.loc[mask, "person"].values).mean().dropna().to_numpy()
        if len(ref) < MIN_ANCHOR:
            continue
        inc = samples["cohort"].eq(cohort)
        v = x.loc[inc, feature].dropna()
        for s, val in v.items():
            rows.append({"sample": s, "cohort": cohort, "condition": samples.at[s, "condition"],
                         "site": samples.at[s, "site"], "ours": bool(samples.at[s, "ours"]),
                         "percentile": float(percentileofscore(ref, val, kind="mean")), "anchor": what})
    return pd.DataFrame(rows, columns=["sample", "cohort", "condition", "site", "ours", "percentile", "anchor"])


# =============================================================== similarity of effect profiles
def similarity(eff: pd.DataFrame) -> pd.DataFrame:
    """Spearman correlation of the effect profiles (g over features) of every pair of cohort x condition, over
    the features both have (at least MIN_SHARED; else empty)."""
    if eff.empty:
        return pd.DataFrame()
    eff = eff.assign(label=eff["cohort"] + " · " + eff["condition"])
    wide = eff.pivot_table(index="feature", columns="label", values="g")
    labels = list(wide.columns)
    out = pd.DataFrame(np.nan, index=labels, columns=labels)
    for i, a in enumerate(labels):
        for b in labels[i:]:
            ok = wide[a].notna() & wide[b].notna()
            if ok.sum() >= MIN_SHARED:
                r = float(wide.loc[ok, a].rank().corr(wide.loc[ok, b].rank()))
                out.at[a, b] = out.at[b, a] = r
    return out


# =============================================================== ordination
def ordination(samples: pd.DataFrame, x: pd.DataFrame, how: str = "as measured", max_per_cohort: int = 300,
               seed: int = 7) -> dict:
    """PCA of all cohorts on the shared features. how: 'as measured' | 'centred on own controls' | 'ComBat'.
    Returns coords (PC1, PC2 + sample info), variance, R² of cohort and of condition (PERMANOVA on the
    distances), and a note (why a cohort was left out, or why ComBat cannot be used)."""
    note = ""
    rng = np.random.default_rng(seed)
    keep = []
    for c, idx in samples.groupby("cohort").groups.items():
        idx = list(idx)
        keep += list(rng.choice(idx, max_per_cohort, replace=False)) if len(idx) > max_per_cohort else idx
    s, v = samples.loc[keep], x.loc[keep]
    v = v.loc[:, v.notna().mean() >= MIN_PRESENT_ORD]
    v = v.apply(lambda c: c.fillna(c.min() - np.log(2)))       # log scale: not measured = below detection
    if how == "centred on own controls":
        anc = anchors(s)
        left = sorted(set(s["cohort"]) - set(anc))
        parts = []
        for cohort, (mask, _) in anc.items():
            inc = s["cohort"].eq(cohort)
            parts.append(v[inc] - v[mask & inc].median())
        v = pd.concat(parts) if parts else v.iloc[0:0]
        s = s.loc[v.index]
        if left:
            note = (f"Left out (no controls of their own to centre on): {', '.join(left)}.")
    elif how == "ComBat":
        prot = s["condition"].astype(str) + "|" + s["site"].astype(str)
        if not B.protected_in_every_batch(s["cohort"], s["condition"]):
            return {"coords": pd.DataFrame(), "variance": np.array([]), "r2": pd.DataFrame(),
                    "note": "ComBat cannot be used here: not every cohort holds every condition, so batch and "
                            "disease cannot be told apart (it would remove the disease with the batch). Centre "
                            "on each cohort's own controls instead."}
        v = B.combat(v, s["cohort"], pd.DataFrame({"p": prot}))
    if len(v) < 3 or v.shape[1] < 2:
        return {"coords": pd.DataFrame(), "variance": np.array([]), "r2": pd.DataFrame(),
                "note": note or "Too few samples or shared features."}
    c = v - v.mean()
    u, sv, _ = np.linalg.svd(c.to_numpy(float), full_matrices=False)
    var = sv ** 2 / np.sum(sv ** 2)
    coords = pd.DataFrame(u[:, :2] * sv[:2], index=v.index, columns=["PC1", "PC2"]).join(s)
    D = B.euclidean(v).to_numpy()
    r2 = []
    if s["cohort"].nunique() > 1:
        r = B.permanova(D, s["cohort"], n_perm=99)
        r2.append({"variable": "cohort (batch + who was sampled)", "R2": r["R2"], "p": r["p"]})
    if s["condition"].nunique() > 1:
        r = B.permanova(D, s["condition"], strata=s["cohort"], n_perm=99)
        r2.append({"variable": "condition (within cohort)", "R2": r["R2"], "p": r["p"]})
    return {"coords": coords, "variance": var, "r2": pd.DataFrame(r2), "note": note}


# =============================================================== what is there
def coverage(samples: pd.DataFrame, sources: pd.DataFrame | None = None) -> pd.DataFrame:
    """Per cohort: project or public, persons and samples per condition and site, platform, and its source."""
    rows = []
    for cohort, g in samples.groupby("cohort"):
        by = g.groupby(["condition", "site"])["person"].nunique()
        row = {"cohort": cohort, "data": OURS if bool(g["ours"].iloc[0]) else "public",
               "persons": g["person"].nunique(), "samples": len(g),
               "conditions": "; ".join(f"{c} {s}: {n}" for (c, s), n in by.items()),
               "platform": ", ".join(sorted(set(g["platform"].astype(str)) - {""})),
               "controls": anchors(g).get(cohort, (None, "none"))[1]}
        if sources is not None and not sources.empty and "cohort" in sources:
            src = sources[sources["cohort"].eq(cohort)]
            if len(src):
                r = src.iloc[0]
                row.update({"source": r.get("citation", ""), "doi": r.get("doi", ""),
                            "licence": r.get("licence", "")})
        rows.append(row)
    return pd.DataFrame(rows).fillna("")
