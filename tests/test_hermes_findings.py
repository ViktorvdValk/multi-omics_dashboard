"""Fixes for what hermes found on the real data (tasks/0002 report), tested on synthetic data only:
two visits near one timepoint stay apart, the proportions export of a Biotaviz tree reads to the same profile as its
read-count export, and a group label in the stage column is not a stage."""
from pathlib import Path

import numpy as np
import pandas as pd

import datasets as DS
import discovery as D
import load_studies as L
import modalities as R
import skin_engine as E
import study_config as SC


# ------------------------------------------------------------------ timepoints
def test_follow_up2_comes_after_follow_up_and_is_kept_apart():
    md = pd.DataFrame({"timepoint": ["follow-up2", "follow-up", "baseline", "mid2", "mid"]})
    assert E.timepoint_levels(md) == ["baseline", "mid", "mid2", "follow-up", "follow-up2"]
    assert "follow-up2" in DS.CANONICAL_TIMEPOINTS and "follow-up2" in SC.CANONICAL


def test_the_second_visits_of_1806_energy_and_1947_have_their_own_timepoint():
    assert DS._override_timepoint("1806", "111") == "follow-up"
    assert DS._override_timepoint("1806", "112") == "follow-up2"
    assert DS._override_timepoint("1947", "61") == "mid" and DS._override_timepoint("1947", "62") == "mid2"
    assert SC.check(SC.config()) == []


# ------------------------------------------------------------------ Biotaviz: read counts and proportions
def _tree(counts: dict, as_proportions=False) -> pd.DataFrame:
    """A small Biotaviz tree (read without header) for samples {name: {genus: reads}}; as_proportions: the taxon
    rows hold proportions of the sample's reads, the root row still holds the reads (the companion export)."""
    samples = list(counts)
    genera = sorted({g for c in counts.values() for g in c})
    reads = {s: sum(counts[s].values()) + 50 for s in samples}          # 50 reads not assigned to a kingdom
    rows = [["#Class ID", "Class name"] + samples,
            ["1.", "no - Root"] + [reads[s] for s in samples]]
    bacteria = {s: sum(counts[s].values()) for s in samples}
    rows.append(["1.1.", "kingdom - Bacteria"] + [bacteria[s] for s in samples])
    for i, g in enumerate(genera, 1):
        rows.append([f"1.1.{i}.", f"genus - {g}"] + [counts[s].get(g, 0) for s in samples])
    raw = pd.DataFrame(rows).astype(object)
    if as_proportions:
        for r in range(2, len(rows)):
            raw.iloc[r, 2:] = [round(rows[r][2 + j] / reads[s], 6) for j, s in enumerate(samples)]
    return raw.astype(str)


COUNTS = {"S1": {"Staphylococcus": 6000, "Cutibacterium": 3000, "Corynebacterium": 950},
          "S2": {"Staphylococcus": 1000, "Cutibacterium": 7000, "Corynebacterium": 1950}}


def test_a_proportions_export_reads_to_the_same_profile_as_the_read_counts():
    counts, n1 = L.read_biotaviz(_tree(COUNTS), "genus", "counts")
    props, n2 = L.read_biotaviz(_tree(COUNTS, as_proportions=True), "genus", "proportions")
    assert np.allclose(counts.sort_index(axis=1), props.sort_index(axis=1), atol=1e-5)
    assert props.loc["S1", "Unclassified"] < 0.01 and abs(props.loc["S1", "Staphylococcus"] - 6000 / 10000) < 1e-5
    assert any("hold proportions" in n for n in n2) and not any("proportions" in n for n in n1)
    assert L.biotaviz_values(_tree(COUNTS)) == "read counts"
    assert L.biotaviz_values(_tree(COUNTS, as_proportions=True)) == "proportions"
    assert R.recognise(_tree(COUNTS, as_proportions=True))[1] == "Biotaviz tree (proportions)"


def test_percentages_are_read_as_proportions_too():
    raw = _tree(COUNTS, as_proportions=True)
    for r in range(2, len(raw)):
        raw.iloc[r, 2:] = [str(float(v) * 100) for v in raw.iloc[r, 2:]]
    props, notes = L.read_biotaviz(raw, "genus", "percent")
    assert abs(props.loc["S2", "Cutibacterium"] - 0.7) < 1e-5 and any("sums to 100" in n for n in notes)


def _meta(tmp_path):
    """The combined metadata of two skin samples, as Data setup builds it."""
    pd.DataFrame({"sample_id": ["S1", "S2"], "study": ["1806"] * 2, "subject": ["1", "2"], "site": ["skin"] * 2,
                  "lesion_status": ["lesional"] * 2, "timepoint": ["d1"] * 2, "group": ["psoriasis"] * 2}
                 ).to_csv(tmp_path / "meta.csv", index=False)
    return D.combine_metadata([(str(tmp_path / "meta.csv"), "1806")])[0]


def test_both_exports_of_one_sample_are_one_sample_without_discrepancies(tmp_path):
    meta = _meta(tmp_path)
    counts, _ = L.read_biotaviz(_tree(COUNTS), "genus")
    props, _ = L.read_biotaviz(_tree(COUNTS, as_proportions=True), "genus")
    mat, md, notes, flags, origin = L.assemble_microbiome(
        [(counts, {"file": "counts", "study": "1806", "compartment": None}),
         (props, {"file": "proportions", "study": "1806", "compartment": None})], meta)
    assert len(mat) == 2 and (len(flags) == 0 or not flags["rule"].astype(str).str.contains("two files").any())
    assert any("same profile" in n for n in notes) and set(origin.values()) == {"counts"}
    # a sample whose two files really differ is still flagged
    other = props.copy()
    other.loc["S1"] = other.loc["S1"].iloc[::-1].values
    _, _, _, flags, _ = L.assemble_microbiome(
        [(counts, {"file": "counts", "study": "1806", "compartment": None}),
         (other, {"file": "other", "study": "1806", "compartment": None})], meta)
    assert flags["rule"].astype(str).str.contains("two files").sum() == 1


def test_the_microbiome_loader_takes_read_counts_first(tmp_path):
    from modalities import microbiome as MB
    seen = []
    ctx = R.LoadContext(meta_df=_meta(tmp_path),
                        read_microbiome=lambda path, sheet: (seen.append(path) or
                                                             L.read_biotaviz(_tree(COUNTS, path == "p"), "genus")))
    items = [{"path": p, "sheet": None, "file": p, "study": "1806", "part": "from metadata",
              "why": "Biotaviz tree (proportions)" if p == "p" else "Biotaviz tree (read counts)"} for p in ("p", "c")]
    got = MB.load(items, ctx)
    assert seen == ["c", "p"] and any("same profile" in n for n in got.datasets["skin"].notes)


# ------------------------------------------------------------------ stage column
def test_a_group_label_in_the_stage_column_is_not_a_stage(tmp_path):
    base = {"study": ["1947"] * 3, "subject": ["1", "2", "3"], "site": ["skin"] * 3,
            "lesion_status": ["lesional"] * 3, "timepoint": ["visit1"] * 3}
    pd.DataFrame({"sample_id": ["A1", "A2", "A3"], "group": ["MF", "MF", "healthy"],
                  "stage": ["MF", "mycosis fungoides", "healthy"], **base}).to_csv(tmp_path / "old.csv", index=False)
    pd.DataFrame({"sample_id": ["A1", "A2", "A3"], "group": ["MF", "MF", "healthy"],
                  "stage": ["IB", "FMF", ""], **base}).to_csv(tmp_path / "new.csv", index=False)
    combined, disc, notes = D.combine_metadata([(str(tmp_path / "old.csv"), "1947"), (str(tmp_path / "new.csv"), "1947")])
    stages = dict(zip(combined["sample_id"], combined["stage"].fillna("")))
    assert stages == {"A1": "IB", "A2": "FMF", "A3": ""}
    assert not len(disc) or not disc["field"].astype(str).eq("stage").any()
    assert any("not a stage" in n for n in notes)
    assert D.not_a_stage("MF", "MF") and D.not_a_stage("ctcl") and not D.not_a_stage("FMF", "MF")
    assert not D.not_a_stage("IB", "MF") and not D.not_a_stage("")


def _deep_tree(as_proportions=False, n_phyla=4, per_phylum=30) -> pd.DataFrame:
    """A tree listed depth-first, as Biotaviz writes it (no kingdom row): every phylum is followed by its genera, so
    the first 40 rows hold only one or two phyla, whose proportions sum to far less than 1."""
    rng = np.random.default_rng(5)
    samples = ["S1", "S2", "S3"]
    genus = rng.integers(5, 400, (n_phyla * per_phylum, len(samples)))
    reads = genus.sum(axis=0) + 30
    rows = [["#Class ID", "Class name"] + samples, ["1.", "no - Root"] + list(reads)]
    for p in range(n_phyla):
        block = genus[p * per_phylum:(p + 1) * per_phylum]
        rows.append([f"1.{p + 1}.", f"phylum - P{p}"] + list(block.sum(axis=0)))
        rows += [[f"1.{p + 1}.{g + 1}.", f"genus - G{p}_{g}"] + list(block[g]) for g in range(per_phylum)]
    raw = pd.DataFrame(rows).astype(object)
    if as_proportions:
        for r in range(2, len(rows)):
            raw.iloc[r, 2:] = [round(float(v) / reads[j], 6) for j, v in enumerate(rows[r][2:])]
    return raw.astype(str)


def test_the_drive_list_tells_the_exports_apart_from_the_first_rows():
    """Report 0003: from the first 40 rows a proportions export was listed as 'read counts'."""
    props, counts = _deep_tree(as_proportions=True), _deep_tree()
    assert L.biotaviz_values(props) == "proportions" and L.biotaviz_values(counts) == "read counts"
    assert L.biotaviz_values(props.head(40)) == "proportions"
    assert L.biotaviz_values(counts.head(40)) == "read counts"
    assert R.recognise(props.head(40))[1] == "Biotaviz tree (proportions)"
    pct = props.copy()
    for r in range(2, len(pct)):
        pct.iloc[r, 2:] = [str(round(float(v) * 100, 4)) for v in pct.iloc[r, 2:]]
    assert L.biotaviz_values(pct.head(40)) == "proportions"
    a, _ = L.read_biotaviz(counts, "genus")
    b, _ = L.read_biotaviz(props, "genus")
    assert np.allclose(a.sort_index(axis=1), b.sort_index(axis=1), atol=1e-4)
