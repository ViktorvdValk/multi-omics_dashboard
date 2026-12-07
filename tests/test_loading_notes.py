"""Data setup shows only the loading notes worth a look; routine ones stay under "All loading notes".
Synthetic data and made-up note texts only."""
import tempfile

import pytest

import discovery as D
import loading_notes as LN
import make_demo_data as M
import make_demo_skinergy as MS
import modalities as R
from views import data_setup as DSU

# notes that say something went wrong: they must stay visible (texts as the loaders write them, made-up ids)
PROBLEMS = [
    "[energy] study 1806: 30 of 35 patients linked to the metadata file on the first number of the id (e.g. '901_GV' = '901')",
    "[energy] study 1806: 5 of 35 patients not found in the metadata file, e.g. ['x1']; subject ids there look like ['1']",
    "[metadata] combined 300 rows of 3 file(s) into 280 samples; 20 sample(s) are in more than one file; "
    "4 discrepancies (see the list on Data setup)",
    "[energy] blister file: 150 of 158 rows have a 'sample source' in the metadata (by LCAB_ID); blister: 150 rows",
    "[metadata] skin.xlsx: no metadata file found for it",
    "[2230] 3 patient(s) have more than one lesional sample at a timepoint, but the metadata has no column saying which "
    "lesion is the most severe; their lesions are averaged.",
    "[metadata] 2 visit(s) of 1 patient(s) have a LOWER stage than an earlier visit (e.g. p at mid: IA after IB). A stage "
    "never falls, so the earlier stage is used; check these visits in the metadata file",
    "[metadata] 1 visit(s) have more than one stage in the metadata rows: the highest is used",
    "[skin] 4 patient / site / timepoint combination(s) have more than one sample; they are averaged. Check the "
    "timepoint mapping.",
    "[transcriptomics] 3 of 40 sample(s) have no row in the metadata file and are left out (e.g. ['s1'])",
    "[1947] 2 skin row(s) of the metadata have no lesion_status and are not used, e.g. ['x']",
    "[energy] 3 value(s) are not numbers (e.g. ['<LOD']) and count as missing",
    "[metadata] x.csv: cannot read (bad file)",
    "something new that no rule knows",
    "[skin] matched to the metadata file: sample id 500, not in metadata 12",
    "[skin] 3 patient(s) are not in the metadata file (e.g. ['x']): group and severity 'unspecified'",
    "[energy] 4 sample(s) of 2 patient(s) have no global severity in the metadata file at their study, patient and "
    "timepoint",
]
ROUTINE = [
    "[metadata] CHDR1806_DEMO/skin.xlsx: 94 rows (studies 1806)",
    "[metadata] combined 1297 rows of 10 file(s) into 1297 samples; no discrepancies",
    "[energy] study 1806: 35 of 35 patients linked to the metadata file on the first number of the id (e.g. 'a' = 'b')",
    "[skin] matched to the metadata file: sample id 546",
    "[energy] blister file: 158 of 158 rows have a 'sample source' in the metadata (by LCAB_ID); blister: 158 rows",
    "[skin] 20 healthy volunteer(s) were sampled at one timepoint only: they are the reference at every timepoint",
    "[1806] severity derived from PASI (mild <10, moderate 10-<20, severe >=20) for 298 samples",
    "[microbiome] skin_rel.xlsx: the taxon rows hold proportions (a sample sums to 1), not read counts: read as proportions",
    "[metadata] 3 non-lesional row(s) of 2 visit(s) have global severity 0 while the lesional rows of the same visit have "
    "a score: the 0 is ignored (a global severity is one score per visit), so those samples get the visit's score",
    "[skin] matched to the metadata file: sample id 500, patient + site + timepoint 40, patient + timepoint 3",
    "[metadata] skin.xlsx: 2 sample id(s) are not a DS##NBD## id and the row has no sequencing_id (e.g. ['a']); they "
    "will only match on patient + site + timepoint",
    "[metadata] 4 rows share a sample_id within a study (e.g. x); those samples are matched on patient, site and timepoint",
    "[metadata] m.xlsx: 2 row(s) hold a group label, not a stage, in the stage column: left empty there (the stage is "
    "taken from another file if any)",
]


@pytest.mark.parametrize("note", PROBLEMS)
def test_problems_stay_visible(note):
    assert not LN.is_routine(note)


@pytest.mark.parametrize("note", ROUTINE)
def test_routine_notes_are_not_shown(note):
    assert LN.is_routine(note)


def _notes(root):
    studies, _ = D.scan(root)
    chosen = [it for s in studies for it in s.items if it["modality"] != R.UNKNOWN]
    used, _, match_notes = DSU.match_metadata(chosen, studies, "genus")
    return match_notes + DSU.load_bundle_drive(chosen, used, "genus")["notes"]


def test_the_demo_drives_show_only_what_went_wrong():
    notes = _notes(M.make_demo_drive(tempfile.mkdtemp()))
    check, routine = LN.split(notes)
    assert len(routine) > 20
    assert check == [n for n in notes if "no lesion_status and are not used" in n]   # planted in the demo
    notes = _notes(MS.make(tempfile.mkdtemp())[0])
    assert notes and LN.split(notes)[0] == []
