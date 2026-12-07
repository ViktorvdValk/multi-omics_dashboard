"""Rules per visit, on the synthetic SKINERGY drive (made-up data):
- a stage can rise over the visits but never fall (studies.toml stage_order); a sample has the stage of its visit;
- a global severity of 0 on a patient's non-lesional row, while the lesional rows of the visit have a score, is
  ignored: the sample gets the visit's score."""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import discovery as D
import make_demo_skinergy as MS
import modalities as R
import study_config as SC
from views import data_setup as DSU


def _load(root):
    studies, _ = D.scan(root)
    chosen = [it for s in studies for it in s.items if it["modality"] != R.UNKNOWN]
    used, _, _ = DSU.match_metadata(chosen, studies, "genus")
    return DSU.load_bundle_drive(chosen, used, "genus")


@pytest.fixture(scope="module")
def edited(tmp_path_factory):
    root, _ = MS.make(str(tmp_path_factory.mktemp("visits")))
    path = next((Path(root) / MS.FOLDER / "metadata").glob("*.csv"))
    meta = pd.read_csv(path, dtype=str).fillna("")
    mf = sorted(meta.loc[meta["group"].eq("MF"), "subject"].unique(), key=int)
    ad = sorted(meta.loc[meta["group"].eq("AD"), "subject"].unique(), key=int)
    stages = {mf[0]: {"M0": "IA", "M3": "IB", "M6": "IA"},           # falls at M6: keeps IB
              mf[1]: {"M0": "IB", "M3": "", "M6": ""},               # only at baseline: carried forward
              mf[2]: {"M0": "", "M3": "IIA", "M6": ""}}              # before the first staged visit: IIA
    for subj, per_visit in stages.items():
        for visit, stage in per_visit.items():
            meta.loc[meta["subject"].eq(subj) & meta["timepoint"].eq(visit), "stage"] = stage
    zero = meta["subject"].eq(ad[0]) & meta["timepoint"].eq("M0") & ~meta["lesion_status"].eq("lesional")
    meta.loc[zero, "global_severity"] = "0"                           # non-lesional skin, blood, plasma
    meta.to_csv(path, index=False)
    lesional_score = float(meta.loc[meta["subject"].eq(ad[0]) & meta["timepoint"].eq("M0")
                                    & meta["lesion_status"].eq("lesional"), "global_severity"].iloc[0])
    return _load(root), mf, ad, lesional_score


def _per_visit(md, subject, column):
    rows = md[md["patient"].eq(f"{MS.STUDY}|{subject}")]
    return rows.groupby(rows["timepoint"].astype(str))[column].agg(lambda v: sorted(set(v.astype(str))))


def test_a_stage_rises_but_never_falls(edited):
    b, mf, _, _ = edited
    for name in ("transcriptomics", "lipidomics", "proteomics"):
        md = b["datasets"][name].md
        assert dict(_per_visit(md, mf[0], "severity")) == {"baseline": ["ia"], "mid": ["ib"], "follow-up": ["ib"]}
        assert set(_per_visit(md, mf[1], "severity").sum()) == {"ib"}
        assert set(_per_visit(md, mf[2], "severity").sum()) == {"iia"}
    notes = " ".join(b["notes"])
    assert "LOWER stage than an earlier visit" in notes and "reach a higher stage" in notes


def test_a_zero_global_severity_next_to_a_lesional_score_is_ignored(edited):
    b, _, ad, score = edited
    md = b["datasets"]["transcriptomics"].md
    rows = md[md["patient"].eq(f"{MS.STUDY}|{ad[0]}") & md["timepoint"].eq("baseline")]
    assert set(rows["site"]) == {"lesional", "non-lesional", "blood"}
    assert np.allclose(rows["global_severity"].astype(float), score)
    plasma = b["datasets"]["metabolomics"].md
    p = plasma[plasma["patient"].eq(f"{MS.STUDY}|{ad[0]}") & plasma["timepoint"].eq("baseline")]
    assert len(p) and np.allclose(p["global_severity"].astype(float), score)
    notes = " ".join(b["notes"])
    assert "have global severity 0 while the lesional rows" in notes
    assert "different global severity" not in notes                   # no longer a conflict within the visit
    healthy = md[md["group"].eq("healthy")]
    assert (healthy["global_severity"].astype(float) == 0).all()


def test_stage_order_in_studies_toml():
    r = SC.stage_rank("MF")
    assert r["ia"] < r["ib"] < r["iia"] < r["iib"] < r["iiia"] < r["iva2"] < r["ivb"]
    assert r["iiia"] == r["iiib"] and "fmf" not in r
    assert SC.stage_rank("psoriasis") == {}



def test_1947_gut_samples_are_at_mid_and_follow_up():
    """Maintainer: the 1947 gut samples are taken at the mid and follow-up visits (d1, d83), not at baseline."""
    assert SC.timepoint_overrides()[("1947", "d1")] == "mid" and SC.timepoint_overrides()[("1947", "d83")] == "follow-up"
    import tempfile
    import make_demo_data as M
    root = M.make_demo_drive(tempfile.mkdtemp())
    studies, _ = D.scan(root)
    chosen = [it for s in studies for it in s.items if it["study"] == "1947" and it["modality"] == "microbiome"]
    used, _, _ = DSU.match_metadata(chosen, studies, "genus")
    b = DSU.load_bundle_drive(chosen, used, "genus")
    gut = b["datasets"]["gut"].md
    assert set(gut["timepoint"].astype(str)) == {"mid", "follow-up"}
    assert "different global severity values" not in " ".join(b["notes"])


def test_a_metadata_row_follows_the_mapping_of_its_own_microbiome_file():
    """A label used by both microbiome files can mean another visit in each: a gut row takes the gut's mapping."""
    import datasets as DS
    tab = pd.DataFrame({"dataset": ["Skin microbiome", "Gut microbiome", "Metadata file"], "study": ["1", "1", "1"],
                        "label in file": ["d1", "d1", "x"], "samples": [1, 1, 1],
                        "timepoint": ["baseline", "mid", "follow-up"]})
    rows = pd.DataFrame({"study": ["1"] * 4, "raw_timepoint": ["d1", "d1", "d1", "x"],
                         "site": ["lesional", "gut", "plasma", "gut"]})
    ref = type("Ref", (), {"rows": rows})()
    assert list(DS._ref_timepoints(ref, tab)) == ["baseline", "mid", "baseline", "follow-up"]
