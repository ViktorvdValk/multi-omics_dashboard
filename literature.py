#!/usr/bin/env python3
"""
literature.py -- what is known from the literature, per modality and disease, and what the loaded data shows.

    literature/findings.csv     one row per published finding: modality, disease, feature, how to compute it from
                                the loaded data (measure), comparison, direction, evidence and references
    literature/references.csv   the references (key, authors, year, title, journal, doi, url, checked)
    literature/overview.md      the literature overview, ordered by modality and disease, for reading

Every single-modality page has a 'Literature' tab (views/_literature.py): the findings for the diseases that are
loaded, each with a check against the samples selected on the page. That check is DESCRIPTIVE: the direction of
medians (or of a rank correlation), never a test, and it says nothing about significance. Between groups it compares
within a study only (patients with their own study's healthy volunteers, responders with non-responders of the
same study, severity correlations per study), weighting the studies by size: a difference between studies can be
batch (batch.py). A modality without
published findings for a loaded disease shows the findings of related diseases, marked as such.

    python literature.py --bib > references.bib      the references as BibTeX, for a reference manager
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import modalities as R
import skin_engine as E
import study_config as SC

FOLDER = Path(__file__).resolve().with_name("literature")
COMPARISONS = {
    "lesional_vs_nonlesional": "lesional vs non-lesional",
    "lesional_vs_healthy": "lesional vs healthy",
    "nonlesional_vs_healthy": "non-lesional vs healthy",
    "patients_vs_healthy": "patients vs healthy",
    "with_global_severity": "with global severity",
    "with_local_severity": "with local severity",
    "over_treatment": "baseline to follow-up",
    "responders_vs_nonresponders": "responders vs non-responders (baseline)",
}
ARROWS = {"up": "↑", "down": "↓", "none": "≈", "mixed": "⇅"}
EVIDENCE = ("meta-analysis", "systematic review", "several studies", "single study", "mixed")
LITERATURE_ONLY = ("vitiligo",)                 # diseases with findings but without a study here
# the group labels of the metadata that belong to a disease (lower case): studies.toml [diseases]
DISEASE_GROUPS = SC.disease_labels()
# findings of these diseases are shown (marked 'related') for a modality without findings of the loaded disease
# (studies.toml [diseases.X].related)


def diseases() -> tuple:
    return tuple(SC.diseases()) + LITERATURE_ONLY


def related(disease) -> tuple:
    return SC.related(disease)
HEALTHY = "healthy"
MIN_PAIRS, MIN_GROUP, MIN_CORR = 3, 3, 5
# 'about the same' (≈): fewer than this share of pairs move the way of the median, medians differ by less than
# this share, or a rank correlation is weaker than this
SAME_PAIRS, SAME_MEDIANS, SAME_CORR = 0.6, 0.1, 0.1


# =============================================================== the tables
def load_findings(folder: Path | str | None = None) -> pd.DataFrame:
    f = pd.read_csv(Path(folder or FOLDER) / "findings.csv", dtype=str, keep_default_na=False)
    return f.apply(lambda c: c.str.strip())


def load_references(folder: Path | str | None = None) -> pd.DataFrame:
    r = pd.read_csv(Path(folder or FOLDER) / "references.csv", dtype=str, keep_default_na=False)
    return r.apply(lambda c: c.str.strip()).set_index("key", drop=False)


def check_tables(findings: pd.DataFrame, refs: pd.DataFrame) -> list:
    """Every way the two tables break their rules (empty list: none). Run by tests/test_literature.py."""
    problems = []
    if not findings["id"].is_unique:
        problems.append("findings.csv: ids are not unique")
    if not refs.index.is_unique:
        problems.append("references.csv: keys are not unique")
    for _, r in findings.iterrows():
        where = f"findings.csv {r['id']}"
        if r["modality"] not in R.view_keys():
            problems.append(f"{where}: modality {r['modality']!r} is not one of {R.view_keys()} (modalities/)")
        if r["disease"] not in diseases():
            problems.append(f"{where}: disease {r['disease']!r} is not one of {diseases()}")
        if r["comparison"] not in COMPARISONS:
            problems.append(f"{where}: comparison {r['comparison']!r} is unknown")
        if r["direction"] not in ARROWS:
            problems.append(f"{where}: direction {r['direction']!r} is not one of {list(ARROWS)}")
        if r["evidence"] not in EVIDENCE:
            problems.append(f"{where}: evidence {r['evidence']!r} is not one of {EVIDENCE}")
        if r["measure"] and not re.match(r"^(taxon|derived|metabolite|gene|protein|lipid):.+", r["measure"]):
            problems.append(f"{where}: measure {r['measure']!r} is not taxon:/derived:/metabolite:/gene:/protein:/"
                            "lipid:")
        keys = [k for k in r["refs"].split(";") if k]
        if not keys:
            problems.append(f"{where}: no reference")
        for k in keys:
            if k not in refs.index:
                problems.append(f"{where}: reference {k!r} is not in references.csv")
        if len(r["note"]) > 160:
            problems.append(f"{where}: the note is longer than 160 characters (keep it to one line)")
    for k, r in refs.iterrows():
        if not (r["doi"] or r["url"]):
            if r["journal"] and r["volume_pages"]:
                continue                                         # an old paper without DOI: journal + pages
            problems.append(f"references.csv {k}: no DOI, URL or journal pages")
        if r["checked"] not in ("yes", "partly"):
            problems.append(f"references.csv {k}: checked must be yes or partly")
    return problems


def short_ref(refs: pd.DataFrame, key: str) -> str:
    """'Licht 2024' for a reference key."""
    if key not in refs.index:
        return key
    r = refs.loc[key]
    first = re.split(r"[,;(]", r["authors"])[0].strip().split(" ")[0] if r["authors"] and \
        not r["authors"].startswith("(") else r["journal"]
    return f"{first} {r['year']}"


def citation(refs: pd.DataFrame, key: str) -> str:
    """One line in markdown: authors (year). Title. Journal volume. DOI link."""
    r = refs.loc[key]
    link = f"https://doi.org/{r['doi']}" if r["doi"] else r["url"]
    where = ", ".join(x for x in (r["journal"], r["volume_pages"]) if x)
    text = f"{r['authors']} ({r['year']}). {r['title']}. *{where}*."
    return text + (f" [{r['doi'] or 'link'}]({link})" if link else "")


def to_bibtex(refs: pd.DataFrame) -> str:
    out = []
    for k, r in refs.iterrows():
        fields = {"author": r["authors"].replace(", ", " and ").replace("...", "others"), "year": r["year"],
                  "title": "{" + r["title"] + "}", "journal": r["journal"], "pages": r["volume_pages"],
                  "doi": r["doi"], "url": r["url"]}
        body = ",\n".join(f"  {f} = {{{v}}}" for f, v in fields.items() if v)
        out.append(f"@article{{{k},\n{body}\n}}")
    return "\n\n".join(out) + "\n"


# =============================================================== which findings a page shows
def disease_of(group) -> str | None:
    return SC.disease_of(group)


def loaded_diseases(md: pd.DataFrame) -> list:
    return [d for d in SC.disease_labels() if any(disease_of(g) == d for g in pd.unique(md["group"].astype(str)))]


def select(findings: pd.DataFrame, modality: str, diseases) -> pd.DataFrame:
    """The findings of `modality` for every loaded disease ('for'); where a disease has none for this modality,
    the findings of its related diseases (column 'related' True)."""
    rows = []
    for d in diseases:
        own = findings[findings["modality"].eq(modality) & findings["disease"].eq(d)]
        related = own.empty
        if related:
            own = findings[findings["modality"].eq(modality) & findings["disease"].isin(SC.related(d))]
        rows.append(own.assign(**{"for": d, "related": related}))
    return pd.concat(rows, ignore_index=True) if rows else findings.iloc[0:0].assign(**{"for": "", "related": False})


# =============================================================== the check against the loaded data
def values(ds, measure: str) -> tuple[pd.Series | None, str]:
    """(value per sample, kind) of a finding's measure in a Dataset; (None, reason) when it cannot be computed.
    kind: 'share' (relative abundance), 'ln' (log concentration) or 'value'."""
    if not measure:
        return None, "not computed from these data"
    kind, _, name = measure.partition(":")
    if kind == "taxon":
        cols = {str(c).lower(): c for c in ds.mat.columns}
        hit = next((cols[a.lower()] for a in name.split("|") if a.lower() in cols), None)
        if hit is None:
            return None, "taxon not in the loaded rank"
        mat = ds.mat
        share = mat[hit] / mat.sum(axis=1).replace(0, np.nan) if ds.kind != "compositional" else mat[hit]
        return share.astype(float), "share"
    if kind == "derived":
        if ds.derived is None or name not in ds.derived.columns:
            return None, "index not computed"
        return pd.to_numeric(ds.derived[name], errors="coerce"), "value"
    if kind in ("metabolite", "gene", "protein", "lipid"):
        cols = {str(c).strip().lower(): c for c in ds.mat.columns}
        hit = next((cols[a.strip().lower()] for a in name.split("|") if a.strip().lower() in cols), None)
        if hit is None:
            return None, "not in this panel"
        lo = getattr(ds, "log_observed", None)
        v = lo[hit] if lo is not None and hit in lo.columns else np.log(ds.mat[hit].where(ds.mat[hit] > 0))
        return pd.to_numeric(v, errors="coerce"), "ln"
    return None, "unknown measure"


def _fmt(x, kind) -> str:
    if pd.isna(x):
        return "–"
    if kind == "share":
        return f"{100 * x:.1f}%"
    if kind == "ln":
        return f"{np.exp(x):.3g}"
    return f"{x:.3g}"


def _sign(x) -> str:
    return "none" if pd.isna(x) or x == 0 else "up" if x > 0 else "down"


def _rank_corr(x: pd.Series, y: pd.Series) -> float:
    ok = x.notna() & y.notna()
    if ok.sum() < MIN_CORR or x[ok].nunique() < 2 or y[ok].nunique() < 2:
        return np.nan
    return float(x[ok].rank().corr(y[ok].rank()))


def _combine_medians(groups: list, kind: str, unit, left_out: list) -> dict:
    """Direction of group a vs group b from per-study pairs (a, b): the size-weighted mean of the per-study median
    differences, so that a difference between studies (batch) never becomes a difference between groups."""
    diffs = [a.median() - b.median() for a, b in groups]
    sizes = [len(a) + len(b) for a, b in groups]
    scales = [max(abs(a.median()), abs(b.median())) if kind != "ln" else 1.0 for a, b in groups]
    d, scale = float(np.average(diffs, weights=sizes)), float(np.average(scales, weights=sizes))
    direction = "none" if abs(d) < SAME_MEDIANS * scale else _sign(d)
    na, nb = sum(len(a) for a, _ in groups), sum(len(b) for _, b in groups)
    ua, ub = (unit, unit) if isinstance(unit, str) else unit
    if len(groups) == 1:
        a, b = groups[0]
        text = f"{ARROWS[direction]} median {_fmt(a.median(), kind)} vs {_fmt(b.median(), kind)} "
        text += f"({na} vs {nb} people)" if ua == ub else f"({na} {ua} vs {nb} {ub})"
    else:
        same = sum(_sign(x) == direction for x in diffs)
        text = (f"{ARROWS[direction]} in {same} of {len(groups)} studies, each against its own "
                f"{'healthy volunteers' if ua == ub else ub} ({na} vs {nb})")
    if left_out:
        text += f"; study {', '.join(left_out)} left out (too few of its own)"
    return {"direction": direction, "text": text}


def check(ds, md: pd.DataFrame, finding, disease: str) -> dict:
    """What the selected samples (md) show for one finding, for the patients of `disease`.
    Returns {'direction': up/down/none/None, 'text': ...}. Descriptive only: medians or a rank correlation."""
    v, kind = values(ds, finding["measure"])
    if v is None:
        return {"direction": None, "text": kind}
    v = v.reindex(md.index)
    dis = md["group"].map(disease_of).eq(disease)
    healthy = md["group"].astype(str).str.lower().eq(HEALTHY)
    site = md["site"].astype(str)
    tp = md["timepoint"].astype(object).where(md["timepoint"].notna(), "").astype(str)
    comp = finding["comparison"]
    own_site = finding["site"] or (R.view(ds.name).default_site if R.view(ds.name) else "lesional")

    study = md["study"].astype(str)
    studies = sorted(study[dis].unique())

    def per_patient(mask):
        return v[mask].groupby(md.loc[mask, "patient"].astype(str)).mean().dropna()

    if comp == "lesional_vs_nonlesional":
        key = md["patient"].astype(str) + "|" + tp
        les = v[dis & site.eq("lesional")].groupby(key[dis & site.eq("lesional")]).mean()
        nl = v[dis & site.eq("non-lesional")].groupby(key[dis & site.eq("non-lesional")]).mean()
        d = (les - nl).dropna()
        if len(d) < MIN_PAIRS:
            return {"direction": None, "text": f"too few lesional / non-lesional pairs ({len(d)})"}
        direction = _sign(d.median())
        k = int((np.sign(d) == {"up": 1, "down": -1}.get(direction, 0)).sum())
        direction = direction if k >= SAME_PAIRS * len(d) else "none"
        return {"direction": direction, "text": f"{ARROWS[direction]} in {k} of {len(d)} pairs"}
    if comp in ("lesional_vs_healthy", "nonlesional_vs_healthy", "patients_vs_healthy"):
        psite = {"lesional_vs_healthy": "lesional", "nonlesional_vs_healthy": "non-lesional"}.get(comp, own_site)
        hsite = (psite,) if comp == "patients_vs_healthy" else ("healthy", "non-lesional")
        groups, left_out = [], []
        for s in studies:                                    # batch: patients against their own study's volunteers
            ins = study.eq(s)
            p, h = per_patient(dis & ins & site.eq(psite)), per_patient(healthy & ins & site.isin(hsite))
            (groups.append((p, h)) if len(p) >= MIN_GROUP and len(h) >= MIN_GROUP else left_out.append(s))
        if not groups:
            return {"direction": None, "text": "too few people: no study with at least 3 of its own patients and 3 "
                                               "of its own healthy volunteers here (patients are not compared with other studies' "
                                               "volunteers: batch)"}
        return _combine_medians(groups, kind, "people", left_out)
    if comp in ("with_global_severity", "with_local_severity"):
        col = "global_severity" if comp == "with_global_severity" else "local_severity"
        mask = dis & site.eq(own_site if comp == "with_global_severity" else "lesional")
        score = pd.to_numeric(md[col], errors="coerce") if col in md else pd.Series(np.nan, index=md.index)
        rs, ns = [], []
        for s in studies:                                    # within study: scores and batches differ between them
            m = mask & study.eq(s)
            r = _rank_corr(v[m], score[m])
            if not pd.isna(r):
                rs.append(r), ns.append(int((v[m].notna() & score[m].notna()).sum()))
        if not rs:
            return {"direction": None, "text": "too few samples with a severity score"}
        r = float(np.average(rs, weights=ns))
        direction = "none" if abs(r) < SAME_CORR else _sign(r)
        where = f", within {len(rs)} studies" if len(rs) > 1 else ""
        return {"direction": direction, "text": f"{ARROWS[direction]} rank correlation {r:+.2f} "
                                                f"(n {sum(ns)}{where})"}
    if comp == "over_treatment":
        order = {t: i for i, t in enumerate(E.TIMEPOINT_ORDER)}
        mask = dis & site.eq(own_site) & tp.isin(order)
        g = pd.DataFrame({"p": md.loc[mask, "patient"].astype(str), "t": tp[mask].map(order), "v": v[mask]}).dropna()
        g = g.groupby(["p", "t"])["v"].mean().reset_index()
        first = g.loc[g.groupby("p")["t"].idxmin()].set_index("p")
        last = g.loc[g.groupby("p")["t"].idxmax()].set_index("p")
        d = (last["v"] - first["v"])[last["t"] > first["t"]]
        if len(d) < MIN_PAIRS:
            return {"direction": None, "text": f"too few patients with two timepoints ({len(d)})"}
        direction = _sign(d.median())
        k = int((np.sign(d) == {"up": 1, "down": -1}.get(direction, 0)).sum())
        direction = direction if k >= SAME_PAIRS * len(d) else "none"
        return {"direction": direction, "text": f"{ARROWS[direction]} in {k} of {len(d)} patients"}
    if comp == "responders_vs_nonresponders":
        import response as RS
        table = RS.classify(ds.md)
        table = table[table["disease"] == disease]
        base = table["baseline_visit"].to_dict()
        pat = md["patient"].astype(str)
        at_base = pd.Series([base.get(p) == t for p, t in zip(pat, tp)], index=md.index) & site.eq(own_site)
        vals = v[at_base].groupby(pat[at_base]).mean().dropna()
        groups, left_out = [], []
        for s in sorted(set(table["study"].astype(str))):
            t = table[table["study"].astype(str).eq(s)]
            r = vals[vals.index.isin(t.index[t["response"].isin(RS.RESPONDING)])]
            n = vals[vals.index.isin(t.index[t["response"].eq("non-responder")])]
            (groups.append((r, n)) if len(r) >= MIN_GROUP and len(n) >= MIN_GROUP else left_out.append(s))
        if not groups:
            return {"direction": None, "text": "too few responders or non-responders (at least 3 of each in a study)"}
        return _combine_medians(groups, kind, ("responders", "non-responders"), left_out)
    return {"direction": None, "text": "comparison not computed"}


def agreement(literature: str, data: str | None) -> str:
    """✓ same direction, ✗ opposite, – nothing to compare (no data, no direction in the literature)."""
    if data is None or literature not in ("up", "down", "none"):
        return "–"
    if literature == "none":
        return "✓" if data == "none" else "–"
    if data == "none":
        return "–"
    return "✓" if data == literature else "✗"


def page_table(ds, md: pd.DataFrame, findings: pd.DataFrame | None = None,
               refs: pd.DataFrame | None = None) -> tuple[pd.DataFrame, list]:
    """The rows of a page's Literature tab and the reference keys they use. Empty when no disease is loaded."""
    findings = load_findings() if findings is None else findings
    refs = load_references() if refs is None else refs
    sel = select(findings, ds.name, loaded_diseases(md))
    rows, keys = [], []
    for _, f in sel.iterrows():
        c = check(ds, md, f, f["for"])
        refkeys = [k for k in f["refs"].split(";") if k]
        keys += refkeys
        site = f" ({f['site']})" if f["site"] else ""
        rows.append({
            "Disease": f["for"] + (f" (from {f['disease']})" if f["related"] else ""),
            "Finding": f["feature"],
            "Literature": f"{ARROWS[f['direction']]} {COMPARISONS[f['comparison']]}{site}",
            "This data": c["text"],
            "Agree": agreement(f["direction"], c["direction"]),
            "Evidence": f["evidence"],
            "Sources": "; ".join(short_ref(refs, k) for k in refkeys),
            "Note": f["note"],
        })
    return pd.DataFrame(rows), list(dict.fromkeys(keys))


if __name__ == "__main__":
    if "--bib" in sys.argv:
        sys.stdout.write(to_bibtex(load_references()))
    else:
        problems = check_tables(load_findings(), load_references())
        print("\n".join(problems) if problems else "literature tables: no problems")
