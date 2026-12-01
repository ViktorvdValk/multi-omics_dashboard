"""Timepoints: mid2 is a visit of its own between mid and follow-up (synthetic data only)."""
import pandas as pd

import datasets as DS
import make_demo_data
import skin_engine as E
from views import data_setup as DSU


class Fake:                                   # just what timepoint_map reads
    def __init__(self, label, study, labels):
        self.label, self.md = label, pd.DataFrame({"study": [study] * len(labels)})
        self.raw_timepoint = pd.Series(labels)


def test_mid2_lies_between_mid_and_follow_up():
    md = pd.DataFrame({"timepoint": ["follow-up", "mid2", "baseline", "mid"]})
    assert E.timepoint_levels(md) == ["baseline", "mid", "mid2", "follow-up"]
    assert "mid2" in DS.CANONICAL_TIMEPOINTS


def test_1947_skin_visits_are_mapped_apart():
    tab = DS.timepoint_map({"skin": Fake("Skin microbiome", "1947", ["visit1", "visit2", "visit2.1", "visit99"])})
    got = dict(zip(tab["label in file"], tab["timepoint"]))
    assert got == {"visit1": "baseline", "visit2": "mid", "visit2.1": "mid2", "visit99": "follow-up"}


def test_saved_choice_still_wins():
    saved = pd.DataFrame({"dataset": ["Skin microbiome"], "study": ["1947"], "label in file": ["visit2.1"],
                          "timepoint": ["mid"]})                 # as timepoint_map.csv
    tab = DS.timepoint_map({"skin": Fake("Skin microbiome", "1947", ["visit1", "visit2", "visit2.1", "visit99"])}, saved)
    assert dict(zip(tab["label in file"], tab["timepoint"]))["visit2.1"] == "mid"


def test_paired_timepoint_test_with_mid2(tmp_path):
    make_demo_data.main(str(tmp_path / "demo"))
    d = tmp_path / "demo"
    bundle = DSU.load_bundle(str(d), "", "genus", "", "", "", str(d / "meta_data_all3_new.csv"))
    ds = bundle["datasets"]["skin"]
    md = ds.md.copy()
    md["timepoint"] = md["timepoint"].replace({"follow-up": "mid2"})
    S = E.Settings(studies=tuple(md["study"].unique()), groups=tuple(md["group"].unique()),
                   severities=tuple(md["severity"].unique()), n_perm=49)
    tables, _ = E.run_analysis(md, ds.mat, ds.values, S, factor="timepoint", pseudo=ds.pseudo)
    assert tables["beta"]["contrast"].astype(str).str.contains("mid2").any()
