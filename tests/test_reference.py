"""The public reference (reference.py), the Batch and Public data tabs and the page Batch & public data.
Synthetic data only (make_demo_reference.py)."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import make_demo_reference as MR
import reference as RF


# =============================================================== the public reference
@pytest.fixture(scope="module")
def ref_folder(tmp_path_factory):
    return Path(MR.make(str(tmp_path_factory.mktemp("drive") / "PUBLIC_REFERENCE")))


def test_names_are_harmonised():
    assert RF.genus_of("Propionibacterium acnes") == "Cutibacterium"
    assert RF.genus_of("D_0__Bacteria; D_5__Corynebacterium 1; D_6__x") == "Corynebacterium"
    assert RF.genus_of("Prevotella_9") == "Prevotella" and RF.genus_of("uncultured bacterium") is None
    assert RF.genus_of("Lachnospiraceae_NK4A136_group") is None
    assert RF.ceramide_class("Cer[NS]") == "NS" and RF.ceramide_class("CER[NP] C44") == "NP"
    assert RF.ceramide_class("EOS") == "EOS"
    assert RF.metabolite_name("Succinic acid") == "succinate"
    assert RF.condition_of("Healthy control") == "healthy" and RF.condition_of("mycosis fungoides") == "MF"
    assert RF.site_of("serum") == "blood" and RF.site_of("contralateral") == "non-lesional"


def test_the_synthetic_reference_loads(ref_folder):
    assert RF.find(ref_folder.parent) == ref_folder
    assert set(RF.available(ref_folder)) == set(RF.MODALITIES)
    ref = RF.load(ref_folder, "skin_microbiome")
    assert not ref.notes and "Cutibacterium" in ref.values.columns and "Propionibacterium" not in ref.values.columns
    assert set(ref.samples["condition"]) == {"MF", "AD", "healthy"}
    cer = RF.load(ref_folder, "ceramides")
    assert {"NS", "NP", "EOS"} <= set(cer.values.columns)                    # classes from classes and species
    met = RF.load(ref_folder, "metabolites")
    assert set(met.samples["site"]) == {"blood"} and "succinate" in met.values.columns


def test_a_broken_reference_says_what_is_wrong(tmp_path):
    d = tmp_path / "PUBLIC_REFERENCE" / "gut_microbiome"
    d.mkdir(parents=True)
    pd.DataFrame({"sample": ["a", "a"], "cohort": ["X", "X"], "condition": ["healthy", "healthy"]}).to_csv(
        d / "samples.csv", index=False)
    pd.DataFrame({"sample": ["a", "b"], "Bacteroides": [1, 2]}).to_csv(d / "values.csv", index=False)
    ref = RF.load(d.parent, "gut_microbiome")
    assert any("not unique" in n for n in ref.notes) and any("not in samples.csv" in n for n in ref.notes)
    assert any("no source" in n for n in ref.notes)


def _toy_project(ref):
    """A project dataset in the reference's genera: study 1 with volunteers, study 2 without; a batch shift."""
    rng = np.random.default_rng(6)
    genera = list(ref.values.columns)
    rows, mats = [], []
    for study, n_hv, bias in (("1947", 8, 1.0), ("2230", 0, 3.0)):
        for i in range(12):
            for site in ("lesional", "non-lesional"):
                w = np.ones(len(genera))
                if site == "lesional":
                    w[genera.index("Staphylococcus")] *= 4
                w[genera.index("Cutibacterium")] *= bias
                rows.append({"study": study, "patient": str(i), "group": "MF", "site": site,
                             "timepoint": "baseline"})
                mats.append(rng.dirichlet(w * 5))
        for i in range(n_hv):
            rows.append({"study": study, "patient": f"h{i}", "group": "healthy", "site": "healthy",
                         "timepoint": "baseline"})
            mats.append(rng.dirichlet(np.ones(len(genera)) * 5))
    md = pd.DataFrame(rows)
    mat = pd.DataFrame(mats, index=md.index, columns=genera)

    class DS:
        pass
    ds = DS()
    ds.md, ds.mat, ds.name, ds.feature_label = md, mat, "skin", "taxon"
    return ds


def test_positioning_compares_within_cohorts_only(ref_folder):
    ref = RF.load(ref_folder, "skin_microbiome")
    ds = _toy_project(ref)
    s, x, feats = RF.combined(ds, ref)
    assert "Staphylococcus" in feats and set(s.loc[s["ours"].astype(bool), "cohort"]) == {"CHDR 1947", "CHDR 2230"}
    paired = RF.effects(s, x, "lesional vs non-lesional (same person)")
    st = paired[paired["feature"].eq("Staphylococcus")].set_index("cohort")
    assert {"CHDR 1947", "CHDR 2230", "Synthetic MF paired"} <= set(st.index)
    assert (st["g"] > 0).all() and st.loc["CHDR 2230", "paired"]
    unpaired = RF.effects(s, x, "lesional vs healthy controls")
    assert "CHDR 2230" not in set(unpaired["cohort"])                         # no volunteers of its own
    pooled = RF.pool(paired)
    pos = RF.position(paired, pooled)
    assert set(pos["cohort"]) == {"CHDR 1947", "CHDR 2230"} and pos["verdict"].notna().all()
    a = RF.anchored(s, x, "Staphylococcus")
    assert a.groupby("anchor")["cohort"].unique().map(set).to_dict()["own patients' non-lesional skin"] >= {
        "CHDR 2230", "Synthetic MF paired"}
    hv = a[a["condition"].eq("healthy")]
    assert 35 < hv["percentile"].median() < 65
    les = a[a["site"].eq("lesional")].groupby("cohort")["percentile"].median()
    assert (les > 60).all()
    sim = RF.similarity(paired)
    assert sim.loc["CHDR 1947 · MF", "Synthetic MF paired · MF"] > 0


def test_ordination_shows_the_batch_and_refuses_an_unsafe_combat(ref_folder):
    ref = RF.load(ref_folder, "metabolites")
    s = ref.samples.assign(ours=False)
    x = RF.scale(ref.values, "metabolites", list(ref.values.columns))
    raw = RF.ordination(s, x, "as measured")
    cen = RF.ordination(s, x, "centred on own controls")
    r_raw = raw["r2"].set_index("variable")["R2"].iloc[0]
    r_cen = cen["r2"].set_index("variable")["R2"].iloc[0]
    assert r_raw > 0.5 and r_cen < r_raw / 2                                  # other units = batch
    combat = RF.ordination(s, x, "ComBat")
    assert combat["coords"].empty and "cannot be used" in combat["note"]


# =============================================================== the pages
@pytest.fixture(scope="module")
def demo_drive(tmp_path_factory):
    import discovery as D
    import make_demo_data as M
    from views import data_setup as DSU
    out = M.make_demo_drive(str(tmp_path_factory.mktemp("drive")))
    studies, _ = D.scan(out)
    chosen = [it for s in studies for it in s.items if it["modality"] != "unknown"]
    used, _, _ = DSU.match_metadata(chosen, studies, "genus")
    return out, DSU.load_bundle_drive(chosen, used, "genus")


def test_the_demo_drive_has_a_synthetic_reference(demo_drive):
    out, _ = demo_drive
    assert set(RF.available(RF.find(out))) == set(RF.MODALITIES)


def test_the_batch_and_public_data_tabs_render(demo_drive):
    from streamlit.testing.v1 import AppTest
    out, b = demo_drive
    at = AppTest.from_string("import modalities as R\nR.page_function(R.view('skin'))()", default_timeout=600)
    at.session_state["bundle"] = b
    at.session_state["cfg_drive"] = out
    at.run()
    assert not at.exception, [str(e.value) for e in at.exception]
    labels = [t.label for t in at.tabs]
    assert {"Batch", "Public data", "Effects per cohort", "Anchored percentiles", "Ordination"} <= set(labels)
    at.button(key="skin_bt_run").click()
    at.run()
    assert not at.exception, [str(e.value) for e in at.exception]
    page = AppTest.from_string("from views import batch_reference\nbatch_reference.render()", default_timeout=600)
    page.session_state["bundle"] = b
    page.session_state["cfg_drive"] = out
    page.run()
    assert not page.exception, [str(e.value) for e in page.exception]
