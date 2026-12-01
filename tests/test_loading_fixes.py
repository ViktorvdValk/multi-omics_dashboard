"""Regression tests for the loading fixes of the code review (synthetic data only, no patient data).

Run:  hermes\\python.cmd -m pytest tests
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import datasets as DS
import discovery as D
import load_studies as L
import skin_engine as E

COLS = dict(region_location="", region="", global_severity="3", stage="ia", timepoint="1", group="MF", site="skin")


def test_only_the_given_metadata_files_are_read(tmp_path, monkeypatch):
    """No reference table, mapping table or other file is looked for: only the metadata files that are given."""
    looked_at = []
    real_is_file, real_read_csv = Path.is_file, pd.read_csv
    monkeypatch.setattr(Path, "is_file", lambda self: looked_at.append(str(self)) or real_is_file(self))
    monkeypatch.setattr(pd, "read_csv", lambda src, *a, **k: (looked_at.append(str(src)) if isinstance(src, (str, Path))
                                                              else None) or real_read_csv(src, *a, **k))
    path = tmp_path / "meta.csv"
    pd.DataFrame({"sample_id": ["X1"], "study": ["1806"], "subject": ["10"], "group": [""],
                  "site": ["skin"]}).to_csv(path, index=False)
    combined, _, notes = D.combine_metadata([(str(path), "1806")])
    assert all(p == str(path) for p in looked_at), looked_at
    assert combined.loc[0, "group"] == ""                   # nothing filled in from elsewhere
    assert not any("reference" in n for n in notes)


def test_disagreement_between_metadata_files_is_listed(tmp_path):
    row = {"sample_id": "X1", "study": "1806", "subject": "10", "group": "psoriasis", "site": "skin"}
    pd.DataFrame([{**row, "stage": "mild"}]).to_csv(tmp_path / "a.csv", index=False)
    pd.DataFrame([{**row, "stage": "severe"}]).to_csv(tmp_path / "b.csv", index=False)
    _, disc, _ = D.combine_metadata([(str(tmp_path / "a.csv"), "1806"), (str(tmp_path / "b.csv"), "1947")])
    assert ((disc["field"] == "stage") & (disc["kind"] == "between files")).any()


def test_biotaviz_empty_header_cell_does_not_shift_samples():
    raw = pd.DataFrame([["#class", "class id", "S1", "", "S2"],
                        ["1.", "no - Root", "100", "", "200"],
                        ["1.1.", "genus - A", "60", "", "50"],
                        ["1.2.", "genus - B", "40", "", "150"]])
    mat, _ = L.read_biotaviz(raw, "genus")
    assert mat.loc["S2", "A"] == pytest.approx(0.25) and mat.loc["S2", "B"] == pytest.approx(0.75)


def test_biotaviz_duplicate_sample_column_uses_the_first():
    raw = pd.DataFrame([["#class", "class id", "S1", "S1"],
                        ["1.", "no - Root", "100", "50"],
                        ["1.1.", "genus - A", "100", "10"]])
    mat, notes = L.read_biotaviz(raw, "genus")
    assert list(mat.index) == ["S1"] and mat.loc["S1", "A"] == pytest.approx(1.0)
    assert any("twice" in n for n in notes)


def test_same_sample_id_in_two_studies_keeps_its_own_profile():
    meta = pd.DataFrame({"sample_id": ["BC01", "BC02", "BC03", "BC01", "BC04", "BC05"],
                         "study": ["1806"] * 3 + ["1947"] * 3, "subject": ["1", "2", "3", "5", "6", "7"],
                         "lesion_status": ["lesional"] * 6, **COLS})
    m1806 = pd.DataFrame({"T1": [0.7, .5, .5], "T2": [0.3, .5, .5]}, index=["BC01", "BC02", "BC03"])
    m1947 = pd.DataFrame({"T1": [0.1, .5, .5], "T2": [0.9, .5, .5]}, index=["BC01", "BC04", "BC05"])
    mat, md, _, flags, _ = L.assemble_microbiome(
        [(m1806, {"file": "a.xlsx", "study": "1806", "compartment": "skin"}),
         (m1947, {"file": "b.xlsx", "study": "1947", "compartment": "skin"})], meta)
    assert mat.loc["1806|BC01", "T1"] == pytest.approx(0.7)
    assert mat.loc["1947|BC01", "T1"] == pytest.approx(0.1)
    assert len(flags) == 0


def test_affected_skin_is_not_gut():
    assert not re.search(L.GUT_PATTERN, "affected skin swab")
    assert re.search(L.GUT_PATTERN, "chdr1806_fc_biotaviz") and re.search(L.GUT_PATTERN, "faeces")


def test_skin_row_without_lesion_status_is_left_out_not_fatal():
    md = pd.DataFrame({"sample_id": list("abcd"), "study": ["2230"] * 4, "subject": ["1", "2", "3", "4"],
                       "lesion_status": ["lesional", "non-lesional", np.nan, "lesional"], **COLS})
    out, notes = L.standardize_study_metadata(md, "2230")
    assert len(out) == 3 and any("no lesion_status" in n for n in notes)


def test_one_patient_with_two_lesions_loads():
    md = pd.DataFrame({"sample_id": list("abcd"), "study": ["2230"] * 4, "subject": ["1", "1", "2", "3"],
                       "lesion_status": ["lesional", "lesional", "non-lesional", "lesional"],
                       "local_severity": ["5", "3", "", "2"], **COLS})
    out, notes = L.standardize_study_metadata(md, "2230")
    assert out.loc["2230|a", "lesion_rank"] == 1 and out.loc["2230|b", "lesion_rank"] == 2
    assert any("more than one lesional sample" in n for n in notes)
    assert list(E.most_severe_lesion(out.iloc[:3]).index) == ["2230|a", "2230|c"]


def test_study_overrides_only_for_files_they_cover():
    class Fake:                                   # just what timepoint_map reads
        def __init__(self, label, study, labels):
            self.label, self.md = label, pd.DataFrame({"study": [study] * len(labels)})
            self.raw_timepoint = pd.Series(labels)
    tab = DS.timepoint_map({"ceramides": Fake("Ceramides", "1947", ["1", "2", "3"]),
                            "energy": Fake("Energy metabolism", "1806", ["0", "28", "111", "112", "nvt"])})
    cer = dict(zip(tab.loc[tab["dataset"] == "Ceramides", "label in file"], tab.loc[tab["dataset"] == "Ceramides", "timepoint"]))
    assert cer == {"1": "baseline", "2": "mid", "3": "follow-up"}
    en = dict(zip(tab.loc[tab["dataset"] == "Energy metabolism", "label in file"],
                  tab.loc[tab["dataset"] == "Energy metabolism", "timepoint"]))
    assert en["28"] == "mid" and en["111"] == "follow-up" and en["112"] == "follow-up2"   # two visits (report 0002)
