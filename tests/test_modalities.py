"""The modality registry (modalities/): the three modalities as before, and a NEW modality that is one file and
nothing else: recognised on the drive, loaded, linked to the metadata, in the overview, the literature check and
the navigation, with the shared page. Synthetic data only."""
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import datasets as DS
import discovery as D
import literature as LIT
import make_demo_data as M
import modalities as R
import overview as O
from views import data_setup as DSU

ROOT = Path(__file__).resolve().parents[1]

# a made-up modality: cytokines in plasma, as hermes might hand it over after a dataset card
TOY = textwrap.dedent('''
    """Cytokines in plasma (a made-up modality for the tests)."""
    import re
    import datasets as DS
    import modalities as R
    from modalities import Loaded, Modality, View

    CYTOKINES = ("il17a", "il22", "ifng", "tnf")

    def is_cytokine(name):
        return re.sub(r"[\\s\\-_]+", "", str(name)).lower() in CYTOKINES

    def recognise(head):
        cells = {re.sub(r"[\\s\\-_]+", "", str(v)).lower() for v in head.iloc[:5].values.ravel()}
        found = [c for c in CYTOKINES if c in cells]
        return "cytokine columns (" + ", ".join(found) + ")" if len(found) >= 2 else ""

    def load(items, ctx):
        parts, notes = [], []
        for it in items:
            tidy, n = DS.tidy_table(ctx.read_full(it["path"], it["sheet"]), ("cytokine",), "cytokines",
                                    default_study=it["study"], default_site="plasma", feature_filter=is_cytokine)
            tidy["site"] = "plasma"
            tidy["_second_lesion"] = False
            parts.append(tidy)
            notes += n
        import pandas as pd
        ds = DS.abundance_dataset("cytokines", R.label("cytokines"), pd.concat(parts, ignore_index=True), notes,
                                  "cytokine")
        return Loaded(datasets={"cytokines": ds}, status={R.label("cytokines"): f"loaded from {len(items)} file(s)"})

    MODALITY = Modality(name="cytokines", label="Cytokines", order=99, recognise=recognise,
                        looks_for="cytokine columns", load=load,
                        views=(View("cytokines", "Plasma cytokines", "Cytokines", colour="red"),))
''')


def test_the_registry_is_complete_and_valid():
    assert R.check() == []
    names = [m.name for m in R.modalities()]
    assert names.index("microbiome") < names.index("energy") < names.index("ceramides")
    assert [v.key for v in R.page_views()] == ["skin", "gut", "energy", "ceramides"]     # drafts: only when loaded
    assert {v.key for v in R.views() if v.draft} >= {"transcriptomics", "proteomics", "metabolomics", "lipidomics",
                                                     "maldi", "spatial_transcriptomics", "spatial_proteomics"}
    assert "transcriptomics" in [v.key for v in R.page_views(["transcriptomics"])]
    assert R.metadata_id_views() == ("skin", "gut")
    assert list(R.choices())[-1] == R.UNKNOWN and R.parts("energy") == ["blister", "plasma"]
    for v in R.views():
        assert callable(R.page_function(v)), v.key
    text = R.not_recognised_text()
    assert text.startswith("no Biotaviz tree") and all(m.looks_for in text for m in R.modalities())
    assert R.location("CHDR1806 skin swabs") == "skin" and R.location("plasma energy") == "plasma"


def test_check_catches_a_broken_modality():
    bad = R.Modality(name="Bad name", label="x", recognise=lambda h: "", load=None, parts=("a", "b"),
                     views=(R.View("skin", "x", "x", kind="counts", colour="pink"),))
    R.register(bad)
    try:
        found = " | ".join(R.check())
    finally:
        R.unregister("Bad name")
    for words in ("lower-case", "no part_of", "also a view", "kind 'counts'", "colour 'pink'"):
        assert words in found, words
    assert R.check() == []


@pytest.fixture()
def toy(tmp_path):
    f = tmp_path / "cytokines.py"
    f.write_text(TOY, encoding="utf-8")
    mod = R.load_file(f)
    yield mod
    R.unregister(mod.name)


@pytest.fixture()
def drive_with_cytokines(tmp_path):
    drive = Path(M.make_demo_drive(str(tmp_path / "drive")))
    study = next(drive.glob("CHDR1806_*"))
    meta = pd.read_csv(next(study.glob("metadata/*plasma*")), dtype=str)
    rng = np.random.default_rng(7)
    data = pd.DataFrame({"LCAB_ID": meta["sample_id"], "Subj_ID": meta["subject"],
                         "Sampling_time": meta["timepoint"],
                         **{c: np.round(rng.lognormal(1, 0.4, len(meta)), 2) for c in ("IL17A", "IL22", "IFNG", "TNF")}})
    (study / "processed" / "cytokines").mkdir()
    data.to_csv(study / "processed" / "cytokines" / "CHDR1806_cytokines_V1.csv", index=False)
    return drive


def test_a_new_modality_is_one_file(toy, drive_with_cytokines):
    assert R.check() == [] and R.view_keys()[-1] == "cytokines"
    studies, _ = D.scan(str(drive_with_cytokines))
    items = [it for s in studies for it in s.items]
    cyto = [it for it in items if it["modality"] == "cytokines"]
    assert len(cyto) == 1 and cyto[0]["why"].startswith("cytokine columns")
    # the files of the existing modalities are recognised as before
    assert {it["modality"] for it in items} == {"microbiome", "energy", "ceramides", "cytokines"}

    chosen = [it for it in items if it["modality"] != R.UNKNOWN]
    used, match, _ = DSU.match_metadata(chosen, studies, "genus")
    picked = match[match["data file"].astype(str).str.contains("cytokines")]
    assert len(picked) == 1 and "plasma" in str(picked.iloc[0].to_dict()).lower()   # its own metadata file
    b = DSU.load_bundle_drive(chosen, used, "genus")
    ds = b["datasets"]["cytokines"]
    assert b["status"]["Plasma cytokines"].startswith("loaded")
    assert set(ds.mat.columns) == {"IL17A", "IL22", "IFNG", "TNF"} and ds.kind == "abundance"
    assert set(ds.md["timepoint"].dropna()) <= set(DS.CANONICAL_TIMEPOINTS)
    assert ds.md["group"].notna().all()                                # linked to the metadata
    # the overview, the literature check and the navigation know it without any other change
    count, hover = O.coverage(b["datasets"])
    assert list(count.columns)[-1] == "cytokines" and count["cytokines"].sum() > 0
    assert "Cytokines" in list(O.coverage_figure(count, hover).data[0].x)            # its short name
    assert any("cytokines" in m for m in O.overlap(b["datasets"])["modalities"])
    finding = LIT.load_findings().iloc[:1].assign(modality="cytokines")
    assert not any("modality" in p for p in LIT.check_tables(finding, LIT.load_references()))
    assert LIT.page_table(ds, ds.md) is not None
    page = R.page_function(R.view("cytokines"))
    assert callable(page) and page.__name__ == "page_cytokines"


def test_the_shared_page_renders_a_new_modality(toy, drive_with_cytokines):
    from streamlit.testing.v1 import AppTest
    studies, _ = D.scan(str(drive_with_cytokines))
    chosen = [it for s in studies for it in s.items if it["modality"] in ("cytokines",)]
    used, _, _ = DSU.match_metadata(chosen, studies, "genus")
    b = DSU.load_bundle_drive(chosen, used, "genus")

    def page():
        import modalities as R
        R.page_function(R.view("cytokines"))()

    at = AppTest.from_function(page, default_timeout=300)
    at.session_state["bundle"] = b
    at.run()
    assert not at.exception, [str(e.value) for e in at.exception]
    assert [t.value for t in at.title][:1] == ["Plasma cytokines"]
    assert "Literature" in [t.label for t in at.tabs]


def test_no_modality_names_left_in_the_shared_code():
    """The lists that used to be spread over the code are gone: discovery, overview, literature and the
    navigation read the registry."""
    for name, pattern in (("discovery.py", "MODALITIES = "), ("discovery.py", "PARTS = "),
                          ("overview.py", "ORDER = "), ("literature.py", "MODALITIES = "),
                          ("app.py", "skin_gut"), ("views/data_setup.py", 'by_mod.get("')):
        assert pattern not in (ROOT / name).read_text(encoding="utf-8"), (name, pattern)
