"""Energy metabolism: only metabolite columns / feature values become features (synthetic data only)."""
import pandas as pd

import ceramide_loader
import datasets as DS
import energy_loader as EL


def _wide(**cols):
    rows = {"Subj_ID": ["10_A", "11_B"], "Sampling_time": ["0", "0"]}
    for c, v in cols.items():
        rows[c] = v
    return pd.DataFrame(rows)


def test_wide_table_non_metabolite_columns_are_not_features():
    raw = _wide(Succinate=[1.0, 2.0], Fumarate=[0.2, 0.3], Age=[42, 55], Dilution=[100, 200])
    tidy, notes = DS.tidy_table(raw, EL.FEATURE_ALIASES, "energy", default_study="1806",
                                default_site="blister", feature_filter=EL.is_metabolite)
    assert sorted(set(tidy["feature"])) == ["Fumarate", "Succinate"]
    assert any("Age" in n and "Dilution" in n for n in notes), notes


def test_metabolite_names_with_unit_and_spellings_are_matched():
    raw = _wide(**{"Succinate (µM)": [1.0, 2.0], "iso-citrate": [3.0, 4.0], "ISOCITRATE": [5.0, 6.0]})
    # units in brackets and hyphen/upper-case spellings are all recognised
    for name in ("Succinate (µM)", "iso-citrate", "ISOCITRATE", "Fumarate (umol/L)"):
        assert EL.is_metabolite(name), name
    for name in ("Age", "Weight", "Dilution", "Injection volume", "Run order"):
        assert not EL.is_metabolite(name), name


def test_long_table_non_metabolite_rows_are_dropped():
    raw = pd.DataFrame({
        "Subj_ID": ["10_A"] * 3, "Sampling_time": ["0"] * 3,
        "metabolite": ["Succinate", "Fumarate", "Age"], "Value": [1.0, 0.2, 42],
    })
    tidy, notes = DS.tidy_table(raw, EL.FEATURE_ALIASES, "energy", default_study="1806",
                                default_site="plasma", feature_filter=EL.is_metabolite)
    assert sorted(set(tidy["feature"])) == ["Fumarate", "Succinate"]
    assert any("Age" in n for n in notes), notes


def test_energy_dataset_uses_the_filter_and_ceramides_do_not():
    raw = _wide(Succinate=[1.0, 2.0], Age=[42, 55])
    ds = EL.energy_dataset({"blister": raw})
    assert set(ds.mat.columns) <= set(["Succinate"]) | {c for c in ds.mat.columns if c.startswith("ln(")}
    assert "Age" not in set(ds.mat.columns)
    # ceramide tables go through tidy_table without a filter and are unchanged
    c = pd.DataFrame({"sample_id": ["s1"], "patient": ["p1"], "timepoint": ["0"], "ceramide": ["NS c34"],
                      "value": [10.0]})
    tidy, notes = DS.tidy_table(c, ceramide_loader.FEATURE_ALIASES, "ceramides", default_study="1806")
    assert "NS c34" in set(tidy["feature"])


def test_discovery_uses_the_same_metabolite_list():
    import modalities as R
    for m in EL.METABOLITES:                    # every metabolite of THE list makes a table an energy table
        head = pd.DataFrame([["LCAB_ID", m.capitalize()], ["x", "1"]])
        assert R.recognise(head)[0] == "energy", m
