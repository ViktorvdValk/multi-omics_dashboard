"""SKINERGY drafts on a synthetic drive (make_demo_skinergy.py): every new file type is recognised and loaded with
its sites and visits, and the response, cross-disease, subtype and literature analyses find the effects the generator
invents. Synthetic data only."""
import numpy as np
import pandas as pd
import pytest

import crossdisease as CD
import discovery as D
import literature as LIT
import make_demo_skinergy as MS
import modalities as R
import omics_loaders as OL
import response as RS
import study_config as SC
import subtypes as ST
from views import data_setup as DSU

EXPECTED = {"SKINERGY_skin_rnaseq_counts_V1.tsv": "transcriptomics",
            "SKINERGY_blood_rnaseq_counts_V1.tsv": "transcriptomics",
            "SKINERGY_tapestrip_lipids_V1.csv": "lipidomics", "SKINERGY_olink_V1.csv": "proteomics",
            "SKINERGY_plasma_metabolomics_V1.csv": "metabolomics", "SKINERGY_maldi_regions_V1.csv": "maldi",
            "SKINERGY_imc_cells_V1.csv": "spatial", "SKINERGY_visium_spots_V1.csv": "spatial"}


@pytest.fixture(scope="module")
def drive(tmp_path_factory):
    return MS.make(str(tmp_path_factory.mktemp("skinergy")))


@pytest.fixture(scope="module")
def bundle(drive):
    studies, _ = D.scan(drive[0])
    chosen = [it for s in studies for it in s.items if it["modality"] != R.UNKNOWN]
    used, _, _ = DSU.match_metadata(chosen, studies, "genus")
    return DSU.load_bundle_drive(chosen, used, "genus"), drive[1]


def _pid(subject):
    return f"{MS.STUDY}|{subject}"


def test_every_file_is_recognised_as_its_modality(drive):
    studies, _ = D.scan(drive[0])
    got = {it["file"]: it["modality"] for s in studies for it in s.items}
    assert got == EXPECTED
    parts = {it["file"]: it["part"] for s in studies for it in s.items}
    assert parts["SKINERGY_imc_cells_V1.csv"] == "proteomics"
    assert parts["SKINERGY_visium_spots_V1.csv"] == "transcriptomics"
    assert parts["SKINERGY_blood_rnaseq_counts_V1.tsv"] == "blood"


def test_narrow_tables_stay_with_their_modality():
    """A table of a few TCA intermediates stays 'energy'; ceramides only stay 'ceramides'."""
    energy = pd.DataFrame([["LCAB_ID", "Subj_ID", "Succinate", "Fumarate", "Malate"], ["S1", "1", "1,2", "0,3", "2"]])
    assert R.recognise(energy)[0] == "energy"
    cer = pd.DataFrame([["sample_id", "Cer[NS] 34:1", "Cer[NP] 42:1", "Cer[AS] 44:1"], ["S1", "1", "2", "3"]])
    assert R.recognise(cer)[0] == "ceramides"


def test_all_drafts_load_with_sites_and_visits(bundle):
    b, _ = bundle
    ds = b["datasets"]
    assert set(ds) == {"transcriptomics", "lipidomics", "proteomics", "metabolomics", "maldi",
                       "spatial_transcriptomics", "spatial_proteomics"}
    assert set(ds["transcriptomics"].md["site"]) == {"lesional", "non-lesional", "healthy", "blood"}
    assert set(ds["proteomics"].md["site"]) == {"lesional", "non-lesional", "healthy", "plasma"}
    assert set(ds["metabolomics"].md["site"]) == {"plasma"}
    assert set(ds["transcriptomics"].md["timepoint"].dropna()) == {"baseline", "mid", "follow-up"}
    groups = {SC.disease_of(g) or g for g in ds["transcriptomics"].md["group"].dropna()}
    assert groups == {"AD", "psoriasis", "HS", "CSU", "CLE", "MF", "healthy"}
    assert {"th2_score", "ifn_score", "bcell_score"} <= set(ds["transcriptomics"].derived.columns)
    assert "cer_short_long" in ds["lipidomics"].derived.columns
    assert all(" | " in c for c in ds["maldi"].mat.columns)
    sp = ds["spatial_proteomics"].mat
    by_region = sp.T.groupby([c.split(" | ")[1] for c in sp.columns]).sum().T
    assert np.allclose(by_region, 1.0)                                 # shares per sample and region
    assert all(s.startswith("loaded") or "draft loader" in s for k, s in b["status"].items() if k != "Metadata")


def test_draft_pages_appear_only_when_loaded(bundle):
    b, _ = bundle
    assert not {v.key for v in R.page_views()} & set(b["datasets"])
    assert {v.key for v in R.page_views(b["datasets"])} >= set(b["datasets"])


def test_response_is_found_as_planted(bundle):
    b, truth = bundle
    t = RS.classify(b["datasets"]["transcriptomics"].md)
    assert set(t["disease"]) == {"AD", "psoriasis", "HS", "CSU", "CLE", "MF"}
    for subject, responder in truth["response"].items():
        if responder is not None:
            assert (t.loc[_pid(subject), "response"] in RS.RESPONDING) == responder, subject
    assert t.loc[t["disease"] == "CSU", "rule"].iloc[0].startswith("UAS7")


def test_rules_judge_as_the_literature_says():
    assert RS.judge(20, 4, SC.response_rule("AD")) == "responder"         # -80%: EASI-75
    assert RS.judge(20, 9, SC.response_rule("AD")) == "partial"           # -55%: EASI-50
    assert RS.judge(20, 12, SC.response_rule("AD")) == "non-responder"
    assert RS.judge(20, 8, SC.response_rule("HS")) == "responder"         # -60%: IHS4-55
    assert RS.judge(30, 6, SC.response_rule("CSU")) == "responder"        # UAS7 at most 6
    assert RS.judge(30, 0, SC.response_rule("CSU")) == "complete"
    assert RS.judge(10, 7.5, SC.response_rule("CLE")) == "partial"        # -25%: at least the 20% change
    assert RS.judge(10, 0, SC.response_rule("MF")) == "complete"
    assert RS.judge(0, 0, SC.response_rule("AD")) is None


def test_baseline_predictor_and_change(bundle):
    b, _ = bundle
    ds = b["datasets"]["transcriptomics"]
    t = RS.classify(ds.md)
    base = RS.baseline_comparison(ds.derived, ds.md, t, "lesional", "HS").set_index("feature")
    assert base.loc["bcell_score", "difference"] < 0 and base.loc["bcell_score", "p"] < 0.05   # non-responders higher
    change = RS.change_comparison(ds.derived, ds.md, t, "lesional", "psoriasis").set_index("feature")
    assert change.loc["th17_score", "difference"] < 0 and change.loc["th17_score", "p"] < 0.05


def test_cross_disease_shared_and_specific(bundle):
    b, _ = bundle
    ds = b["datasets"]["transcriptomics"]
    eff, _ = CD.disease_effects(ds.values, ds.md, "lesional")
    cls = CD.classify_features(eff, 0.05).set_index("feature")
    assert cls.loc["S100A8", "pattern"].startswith("shared") and set(cls.loc["S100A8", "up in"].split(", ")) >= {
        "AD", "HS", "psoriasis"}
    for gene, disease in (("IL13", "AD"), ("IFI27", "CLE"), ("MS4A1", "HS"), ("TOX", "MF")):
        assert cls.loc[gene, "pattern"] == f"specific: {disease}", gene
    assert cls.loc["GENE0001", "pattern"] == "none"


def test_one_or_two_patients_are_no_subtype():
    rng = np.random.default_rng(3)
    z = pd.DataFrame(rng.normal(0, 1, (9, 40)), index=[f"p{i}" for i in range(9)])
    z.iloc[:4, :8] += 3                                                 # 4 vs 5 patients; noise could pair off others
    res = ST.cluster(z)
    assert res["silhouette"].set_index("k").loc[res["k"], "smallest cluster"] >= ST.MIN_CLUSTER


def test_subtypes_find_the_two_ad_groups(bundle):
    b, truth = bundle
    ds = b["datasets"]["transcriptomics"]
    z, info = ST.patient_profiles(ds.values, ds.md, "lesional", "baseline", "AD")
    res = ST.cluster(z)
    assert res["k"] == 2
    planted = pd.Series({_pid(s): v for s, v in truth["subtype"].items() if v is not None}).reindex(z.index)
    tab = pd.crosstab(res["labels"], planted)
    assert (tab.max(axis=1) == tab.sum(axis=1)).all()                  # every cluster is one planted subtype
    assert set(ST.associations(res["labels"], info)["variable"]) >= {"global severity"}


def test_literature_agrees_where_the_generator_follows_it(bundle):
    b, _ = bundle
    want = {"transcriptomics": ["tx-ad-th2", "tx-ad-barrier", "tx-ad-th2-tx", "tx-pso-il17", "tx-pso-il17-tx",
                                "tx-hs-bcell", "tx-hs-bcell-resp", "tx-cle-ifn", "tx-cle-ifn-nl", "tx-cle-ifn-blood"],
            "proteomics": ["prot-ad-ccl17-sev", "prot-ad-ccl17-tx"], "lipidomics": ["lip-ad-shortcer"],
            "metabolomics": ["met-pso-bcaa", "met-ad-oleamide"]}
    f = LIT.load_findings().set_index("id")
    for key, ids in want.items():
        ds = b["datasets"][key]
        for i in ids:
            c = LIT.check(ds, ds.md, f.loc[i], f.loc[i, "disease"])
            assert LIT.agreement(f.loc[i, "direction"], c["direction"]) == "✓", (i, c)


def test_integration_presets():
    import integration as I
    fake = {n: type("V", (), {"site": s})() for n, s in (("Transcriptomics · lesional", "lesional"),
                                                          ("Transcriptomics · blood", "blood"),
                                                          ("Proteomics · plasma", "plasma"),
                                                          ("Lipidomics · lesional", "lesional"),
                                                          ("Lipidomics · non-lesional", "non-lesional"))}
    assert I.approach_views(fake, "lesional site") == ["Transcriptomics · lesional", "Lipidomics · lesional"]
    assert I.approach_views(fake, "systemic") == ["Transcriptomics · lesional", "Transcriptomics · blood",
                                                  "Lipidomics · lesional", "Proteomics · plasma"]
    assert I.approach_views(fake, "free choice") == list(fake)


def test_size_factors_resist_a_few_large_changes():
    rng = np.random.default_rng(1)
    counts = pd.DataFrame(rng.poisson(100, (6, 200)), columns=[f"G{i}" for i in range(200)])
    counts.iloc[3:, :10] *= 20                                          # ten genes go up 20x in half the samples
    sf = OL.size_factors(counts)
    assert sf.max() / sf.min() < 1.3                                    # CPM would shift every other gene


def test_treatment_comes_from_the_metadata(bundle):
    b, _ = bundle
    md = b["datasets"]["transcriptomics"].md
    pat = md.drop_duplicates("patient").set_index("patient")
    assert set(pat.loc[pat["group"].eq("healthy"), "treatment"]) == {""}
    assert set(pat.loc[~pat["group"].eq("healthy"), "treatment"]) == {"treatment A", "treatment B"}
    t = RS.classify(md)
    assert set(t["treatment"]) == {"treatment A", "treatment B"}
    assert "treatment" in RS.summary(t).index.names
    z, info = ST.patient_profiles(b["datasets"]["transcriptomics"].values, md, "lesional", "baseline", "AD")
    labels = ST.cluster(z, k=2)["labels"]
    assert "treatment" in set(ST.associations(labels, info)["variable"])


def test_an_observational_study_has_no_response(bundle, tmp_path, monkeypatch):
    b, _ = bundle
    md = b["datasets"]["transcriptomics"].md
    text = SC.FILE.read_text(encoding="utf-8") + (
        f'\n[studies.{MS.STUDY}]\nname = "demo"\ndiseases = ["AD", "psoriasis", "HS", "CSU", "CLE", "MF"]\n'
        f'id_prefixes = ["{MS.STUDY}"]\nobservational = true\n')
    new = tmp_path / "studies.toml"
    new.write_text(text, encoding="utf-8")
    monkeypatch.setenv("MULTIOMICS_STUDIES", str(new))
    SC.reload()
    try:
        assert SC.check_file() == []
        assert RS.classify(md).empty
        assert RS.observational_studies(md) == [MS.STUDY]
    finally:
        monkeypatch.delenv("MULTIOMICS_STUDIES")
        SC.reload()
    assert SC.observational("2230") and not SC.observational("1806")
    assert len(RS.classify(md)) == 6 * MS.PER_GROUP


def test_treatment_column_spellings_are_recognised():
    import discovery as D
    df = D._std_columns(pd.DataFrame({"Sample ID": ["S1"], "Treatment arm": ["X"]}))
    assert "treatment" in df.columns and "sample_id" in df.columns
