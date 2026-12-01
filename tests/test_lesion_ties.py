"""Two lesions of one patient at one visit with equal local severity: L1 is the most severe (synthetic data)."""
import numpy as np
import pandas as pd

import load_studies as L


def test_equal_scores_lesion_1_first():
    r = L.severity_rank(pd.Series([5.0, 5.0], index=["a", "b"]), pd.Series([2, 1], index=["a", "b"]))
    assert r.tolist() == [2.0, 1.0]


def test_scores_decide_before_lesion_numbers():
    assert L.severity_rank(pd.Series([5.0, 7.0]), pd.Series([1, 2])).tolist() == [2.0, 1.0]


def test_three_lesions_two_with_equal_scores():
    assert L.severity_rank(pd.Series([3.0, 8.0, 3.0]), pd.Series([3, 1, 2])).tolist() == [3.0, 1.0, 2.0]


def test_equal_scores_without_lesion_numbers_share_the_rank():
    assert L.severity_rank(pd.Series([5.0, 5.0]), pd.Series([np.nan, np.nan])).tolist() == [1.0, 1.0]


def test_lesion_numbers_from_codes():
    n = L.lesion_numbers(pd.DataFrame(index=range(6)), pd.Series(["L1", "L2", "X2", "LE2", "lesional_2", "NL"]))
    assert n.tolist()[:5] == [1, 2, 2, 2, 2] and np.isnan(n.iloc[5])


def _rank(local, numbers):
    rows = pd.DataFrame({"local_severity": local, "lesion_number": numbers, "timepoint": ["v1"] * len(local)})
    _, rank, _, notes = L.rank_lesions(rows, pd.Series(["901"] * len(local)),
                                       pd.Series(["lesional"] * len(local), dtype=object), "2230")
    return rank.tolist(), " ".join(notes)


def test_metadata_with_equal_scores():
    rank, notes = _rank(["4", "4"], ["2", "1"])
    assert rank == [2.0, 1.0] and "equal values" in notes


def test_metadata_without_scores_but_lesion_numbers():
    rank, notes = _rank(["", ""], ["1", "2"])
    assert rank == [1.0, 2.0] and "lesion number" in notes
