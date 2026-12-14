"""Tests for subgroups.py (cluster saving, multi-cluster selection, negative labels, lasso extraction, reuse)."""
import pandas as pd

import explore as X
import subgroups as SG


def test_negative_label_default():
    assert SG.negative_label("high_ceramide") == "not high_ceramide"
    assert SG.negative_label("  responder  ") == "not responder"
    assert SG.negative_label("") == "not selected"


def test_build_from_clusters_all_and_subset():
    labels = pd.Series(["1", "2", "3", "1", "2"], index=["P1", "P2", "P3", "P4", "P5"])

    all_c = SG.build_from_clusters(labels)
    assert list(all_c) == ["Cluster 1", "Cluster 2", "Cluster 3", "Cluster 1", "Cluster 2"]

    multi = SG.build_from_clusters(labels, selected_clusters=["1", "3"], name="high_lipid")
    assert multi.to_dict() == {
        "P1": "high_lipid",
        "P2": "not high_lipid",
        "P3": "high_lipid",
        "P4": "high_lipid",
        "P5": "not high_lipid",
    }

    custom_neg = SG.build_from_clusters(labels, selected_clusters=["2"], name="group_A", negative_name="group_B")
    assert custom_neg.to_dict() == {
        "P1": "group_B",
        "P2": "group_A",
        "P3": "group_B",
        "P4": "group_B",
        "P5": "group_A",
    }


def test_build_from_selection_and_extract():
    event = {
        "selection": {
            "points": [
                {"customdata": ["P2"], "point_index": 1},
                {"customdata": ["P4"], "point_index": 3},
                {"customdata": ["P2"], "point_index": 1},
            ]
        }
    }
    picked = SG.extract_selected_patients(event, ["P1", "P2", "P3", "P4"])
    assert picked == ["P2", "P4"]

    s = SG.build_from_selection(["P1", "P2", "P3", "P4"], picked, name="lasso_sub")
    assert s.to_dict() == {"P1": "not lasso_sub", "P2": "lasso_sub", "P3": "not lasso_sub", "P4": "lasso_sub"}


def test_apply_to_metadata_and_explore_vars():
    md = pd.DataFrame({
        "patient": ["P1", "P2", "P3"],
        "study": ["1806", "1806", "1806"],
        "group": ["psoriasis", "psoriasis", "healthy"],
        "severity": ["mild", "severe", "healthy"],
        "site": ["lesional", "lesional", "healthy"],
    })
    labels = pd.Series(["high_lipid", "not high_lipid"], index=["P1", "P2"])
    out = SG.apply_to_metadata(md, {"lipid_sub": {"labels": labels, "source": "ceramides"}})
    assert "lipid_sub" in out.columns
    assert out["lipid_sub"].tolist()[:2] == ["high_lipid", "not high_lipid"]
    assert pd.isna(out["lipid_sub"].iloc[2])
    assert "lipid_sub" in X.meta_variables(out, {})
