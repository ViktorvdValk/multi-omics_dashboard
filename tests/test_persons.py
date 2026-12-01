"""A patient in two studies is one person in tests that pool studies (synthetic data only)."""
from dataclasses import replace

import numpy as np
import pandas as pd

import datasets as DS
import integration as I
import make_demo_data
import skin_engine as E
from ceramide_loader import ceramide_dataset
from views import data_setup as DSU


def _meta(rows):
    cols = ["sample_id", "study", "subject", "observation_unit", "group"]
    m = pd.DataFrame(rows, columns=cols)
    return m.assign(stage="ib", site="skin", lesion_status="lesional", timepoint="1")


def test_ids_with_two_studies_numbers_link_one_person():
    ref = DS.load_metadata_reference(_meta([
        ["S1", "2230", "901", "1393_901_1394_902", "MF"], ["S2", "1947", "902", "", "MF"],
        ["S3", "2230", "27", "", "MF"], ["S4", "1947", "27", "", "healthy"]]))
    assert ref.persons == {"2230|901": "1947|902 = 2230|901", "1947|902": "1947|902 = 2230|901"}
    assert "2230|27" not in ref.persons and "1947|27" not in ref.persons     # same number, different people
    assert any("more than one study" in n for n in ref.notes)


def test_contradicting_ids_are_not_linked():
    ref = DS.load_metadata_reference(_meta([
        ["S1", "2230", "901", "1393_901_1394_902", "MF"], ["S2", "2230", "903", "1393_903_1394_902", "MF"],
        ["S3", "1947", "902", "", "MF"]]))
    assert ref.persons == {}
    assert any("contradict" in n for n in ref.notes)


def test_harmonise_gives_every_sample_its_person():
    ref = DS.load_metadata_reference(_meta([
        ["S1", "2230", "901", "1393_901_1394_902", "MF"], ["S2", "1947", "902", "", "MF"], ["S3", "1947", "27", "", "MF"]]))
    cer = pd.DataFrame({"study": ["2230", "1947", "1947"], "subject": ["901", "902", "27"], "occ": ["1"] * 3,
                        "location": ["L"] * 3, "ceramide": ["NS_C34"] * 3, "value": ["1", "2", "3"]})
    ds = {"ceramides": ceramide_dataset(cer)}
    DS.harmonise(ds, ref)
    person = ds["ceramides"].md.set_index("patient")["person"]
    assert person["2230|901"] == person["1947|902"] == "1947|902 = 2230|901" and person["1947|27"] == "1947|27"


def _old_between(codes, strata, seed, n):
    """make_permuter 'between' as it was before persons, for comparison."""
    rng = np.random.default_rng(seed)
    pat_idx, _ = pd.factorize(pd.Series(strata))
    first = pd.Series(codes).groupby(pat_idx).first().values
    return [first[rng.permutation(len(first))][pat_idx] for _ in range(n)]


def test_between_is_unchanged_without_persons_in_two_studies():
    codes = np.array([0, 0, 1, 1, 2, 2, 0, 1])
    strata = ["a", "a", "b", "b", "c", "c", "d", "e"]
    new = E.make_permuter(codes, "between", strata, None, np.random.default_rng(7))
    assert all((new() == old).all() for old in _old_between(codes, strata, 7, 20))


def test_a_person_in_two_studies_moves_as_one():
    # person P has a unit in study 2230 and one in 1947 (blocks = study, studies pooled); labels differ within P
    codes = np.array([0, 1, 0, 1, 1, 0, 1, 0])
    strata = ["P", "P", "a", "b", "c", "d", "e", "f"]
    blocks = ["2230", "1947", "2230", "2230", "2230", "1947", "1947", "1947"]
    perm = E.make_permuter(codes, "between", strata, blocks, np.random.default_rng(1))
    for _ in range(50):
        out = perm()
        assert out[0] == 0 and out[1] == 1                       # alone in its shape: P keeps its labels
        assert sorted(out[2:5]) == sorted(codes[2:5]) and sorted(out[5:]) == sorted(codes[5:])   # within study


def test_two_such_persons_swap_their_labels_as_a_whole():
    codes = np.array([0, 1, 1, 1, 0, 0])
    strata = ["P", "P", "Q", "Q", "a", "b"]
    blocks = ["2230", "1947", "2230", "1947", "2230", "1947"]
    perm = E.make_permuter(codes, "between", strata, blocks, np.random.default_rng(3))
    seen = {tuple(perm()[:4]) for _ in range(50)}
    assert seen == {(0, 1, 1, 1), (1, 1, 0, 1)}


def test_pooled_analysis_with_a_person_in_two_studies(tmp_path):
    demo = tmp_path / "demo"
    make_demo_data.main(str(demo))
    bundle = DSU.load_bundle(str(demo), "", "genus", "", "", "", str(demo / "meta_data_all3_new.csv"))
    ds = bundle["datasets"]["skin"]
    md = ds.md.copy()
    studies = sorted(md["study"].unique())[:2]
    a, b = (md.loc[md["study"] == s, "patient"].iloc[0] for s in studies)
    md.loc[md["patient"].isin([a, b]), "person"] = f"{a} = {b}"
    S = E.Settings(studies=tuple(studies), groups=tuple(md["group"].unique()), severities=tuple(md["severity"].unique()),
                   n_perm=49, study_mode="adjust")
    for factor in ("severity", "study"):
        tables, _ = E.run_analysis(md, ds.mat, ds.values, S, factor=factor, pseudo=ds.pseudo)
        assert any("permuted together as one person" in n for n in tables["notes"])
        assert len(tables["beta"]) and tables["beta"]["p"].notna().any()
    tables, _ = E.run_analysis(md, ds.mat, ds.values, replace(S, study_mode="separate"), factor="severity",
                               pseudo=ds.pseudo)
    assert not tables["notes"] or not any("one person" in n for n in tables["notes"])   # one study per block


def test_integrated_permutation_keeps_a_person_together():
    meta = pd.DataFrame({"patient": ["2230|901", "1947|902", "2230|1", "2230|2", "1947|5", "1947|6"],
                         "person": ["P", "P", "2230|1", "2230|2", "1947|5", "1947|6"],
                         "study": ["2230", "1947", "2230", "2230", "1947", "1947"],
                         "timepoint": ["baseline"] * 6}, index=list("uvwxyz"))
    perm = I.make_unit_permuter(meta, within_study=False, rng=np.random.default_rng(0))
    for _ in range(30):
        p = perm()
        assert list(p[:2]) == [0, 1]                             # P is not exchanged with a one-study patient
        assert sorted(p[2:]) == [2, 3, 4, 5]
