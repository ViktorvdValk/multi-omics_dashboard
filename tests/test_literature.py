"""The literature tables and the descriptive check against the loaded data (synthetic data only)."""
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import datasets as DS
import literature as LIT


def test_the_tables_keep_their_rules():
    assert LIT.check_tables(LIT.load_findings(), LIT.load_references()) == []


def test_overview_and_references_cite_each_other():
    text = "".join((LIT.FOLDER / f).read_text(encoding="utf-8") for f in ("overview.md", "skinergy.md"))
    cited = set(re.findall(r"\*\*([a-z]+\d{4}[a-z]*)\*\*", text))
    refs = set(LIT.load_references().index)
    assert cited - refs == set()                                   # every key in the overview has a reference
    assert refs - cited == set()                                   # every reference is in the overview


def test_check_tables_catches_mistakes():
    f, r = LIT.load_findings(), LIT.load_references()
    bad = f.copy()
    bad.loc[0, "refs"] = "nobody2099"
    bad.loc[1, "direction"] = "sideways"
    bad.loc[2, "measure"] = "Staphylococcus"
    problems = " ".join(LIT.check_tables(bad, r))
    assert "nobody2099" in problems and "sideways" in problems and "taxon:" in problems


def test_a_modality_without_findings_for_a_disease_shows_related_diseases():
    sel = LIT.select(LIT.load_findings(), "energy", ["MF"])
    assert len(sel) and sel["related"].all() and set(sel["disease"]) <= set(LIT.related("MF"))
    own = LIT.select(LIT.load_findings(), "skin", ["MF"])
    assert len(own) and not own["related"].any() and set(own["disease"]) == {"MF"}


def _dataset(rows, taxa):
    """rows: (patient, group, site, timepoint, {taxon: share}, global, local)."""
    md = pd.DataFrame([{"study": "9999", "patient": f"9999|{p}", "group": g, "site": s, "timepoint": t,
                        "global_severity": gs, "local_severity": ls, "sample": f"s{i}"}
                       for i, (p, g, s, t, _, gs, ls) in enumerate(rows)], index=[f"s{i}" for i in range(len(rows))])
    mat = pd.DataFrame([[r[4].get(x, 0.0) for x in taxa] for r in rows], index=md.index, columns=taxa)
    mat["Other"] = 1 - mat.sum(axis=1)
    return DS.Dataset("skin", "Skin microbiome", "compositional", mat, np.log(mat + 1e-6), md)


def _finding(comparison, direction="up", measure="taxon:Staphylococcus", site=""):
    return pd.Series({"measure": measure, "comparison": comparison, "direction": direction, "site": site})


def test_paired_lesional_vs_non_lesional():
    rows = []
    for p, (les, nl) in enumerate([(0.3, 0.1), (0.4, 0.2), (0.5, 0.1), (0.2, 0.25)], start=901):
        rows += [(p, "MF", "lesional", "baseline", {"Staphylococcus": les}, 10, 5),
                 (p, "MF", "non-lesional", "baseline", {"Staphylococcus": nl}, 10, None)]
    ds = _dataset(rows, ["Staphylococcus"])
    c = LIT.check(ds, ds.md, _finding("lesional_vs_nonlesional"), "MF")
    assert c["direction"] == "up" and c["text"] == "↑ in 3 of 4 pairs"
    assert LIT.agreement("up", c["direction"]) == "✓" and LIT.agreement("down", c["direction"]) == "✗"


def test_split_pairs_are_about_the_same():
    rows = []
    for p, (les, nl) in enumerate([(0.3, 0.1), (0.1, 0.3), (0.4, 0.2), (0.2, 0.4)], start=901):
        rows += [(p, "MF", "lesional", "baseline", {"Staphylococcus": les}, 10, 5),
                 (p, "MF", "non-lesional", "baseline", {"Staphylococcus": nl}, 10, None)]
    ds = _dataset(rows, ["Staphylococcus"])
    c = LIT.check(ds, ds.md, _finding("lesional_vs_nonlesional"), "MF")
    assert c["direction"] == "none"
    assert LIT.agreement("up", c["direction"]) == "–"


def test_patients_against_healthy_and_too_few_people():
    rows = [(p, "psoriasis", "lesional", "baseline", {"Staphylococcus": 0.3 + p / 1e4}, 10, 5) for p in range(1, 5)]
    rows += [(p, "healthy", "healthy", "baseline", {"Staphylococcus": 0.1}, 0, None) for p in range(11, 15)]
    ds = _dataset(rows, ["Staphylococcus"])
    c = LIT.check(ds, ds.md, _finding("lesional_vs_healthy"), "psoriasis")
    assert c["direction"] == "up" and "(4 vs 4 people)" in c["text"]
    few = LIT.check(ds, ds.md.iloc[[0, 1, 4, 5, 6]], _finding("lesional_vs_healthy"), "psoriasis")
    assert few["direction"] is None and "too few" in few["text"]


def test_severity_correlation_and_treatment():
    rows = [(p, "MF", "lesional", "baseline", {"Staphylococcus": p / 100}, 10, p) for p in range(1, 9)]
    rows += [(p, "MF", "lesional", "follow-up", {"Staphylococcus": p / 200}, 5, p) for p in range(1, 9)]
    ds = _dataset(rows, ["Staphylococcus"])
    assert LIT.check(ds, ds.md, _finding("with_local_severity"), "MF")["direction"] == "up"
    treat = LIT.check(ds, ds.md, _finding("over_treatment", "down"), "MF")
    assert treat["direction"] == "down" and treat["text"] == "↓ in 8 of 8 patients"


def test_a_measure_that_cannot_be_computed_says_why():
    rows = [(1, "MF", "lesional", "baseline", {"Staphylococcus": 0.1}, 1, 1)]
    ds = _dataset(rows, ["Staphylococcus"])
    assert LIT.check(ds, ds.md, _finding("lesional_vs_healthy", measure="taxon:Bacillota"), "MF")["direction"] is None
    assert LIT.check(ds, ds.md, _finding("lesional_vs_healthy", measure=""), "MF")["text"] == \
        "not computed from these data"


def test_bibtex_has_every_reference():
    bib = LIT.to_bibtex(LIT.load_references())
    assert all(f"{{{k}," in bib for k in LIT.load_references().index)


@pytest.fixture(scope="module")
def demo_bundle(tmp_path_factory):
    import discovery as D
    import make_demo_data as M
    from views import data_setup as DSU
    out = M.make_demo_drive(str(tmp_path_factory.mktemp("drive")))
    studies, _ = D.scan(out)
    chosen = [it for s in studies for it in s.items if it["modality"] != "unknown"]
    used, _, _ = DSU.match_metadata(chosen, studies, "genus")
    return DSU.load_bundle_drive(chosen, used, "genus")


def test_every_page_of_the_demo_gets_its_findings(demo_bundle):
    for name, ds in demo_bundle["datasets"].items():
        table, keys = LIT.page_table(ds, ds.md)
        assert len(table) and len(keys), name
        assert set(table["Agree"]) <= {"✓", "✗", "–"}
        assert table["This data"].str.len().gt(0).all()
    skin = LIT.page_table(demo_bundle["datasets"]["skin"], demo_bundle["datasets"]["skin"].md)[0]
    assert {"MF", "psoriasis"} <= set(skin["Disease"])
    assert Path(LIT.FOLDER, "overview.md").exists()
