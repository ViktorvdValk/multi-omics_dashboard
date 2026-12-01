"""demo_spec.toml keeps its rules (the repository is public), and check_spec catches what breaks them."""
import copy
from pathlib import Path

import pytest

import make_demo_data as M


def test_the_spec_in_the_repository_keeps_its_rules():
    assert M.check_spec_file() == []


def _broken(change):
    spec = copy.deepcopy(M.load_spec())
    change(spec)
    return M.check_spec(spec)


def _set_key(table, old, new):
    table[new] = table.pop(old)


@pytest.mark.parametrize("what, change", [
    ("an id as a group", lambda s: _set_key(s["studies"]["2230"]["patients"], "MF", "903_XY")),
    ("a count not rounded to 5", lambda s: s["studies"]["2230"]["patients"].update(MF=31)),
    ("a share with 3 decimals", lambda s: s["studies"]["2230"].update(second_lesion=0.333)),
    ("a level with 3 significant digits", lambda s: s["energy"]["level"].update(Succinate=1.27)),
    ("a level in a list with 3 significant digits", lambda s: s["gut_microbiome"]["share"].__setitem__(0, 17.3)),
    ("an unknown field", lambda s: s["studies"]["2230"].update(subjects=["one"])),
    ("an unknown study", lambda s: _set_key(s["studies"], "2230", "2231")),
    ("a file name as a stage", lambda s: s["studies"]["2230"]["stages"].append("list.xlsx")),
    ("a run of 4 digits in a timepoint label",
     lambda s: _set_key(s["studies"]["1806"]["visits"]["skin_microbiome"], "d112", "d20240112")),
    ("an unknown site", lambda s: s["studies"]["1806"]["skin_sites"].append("scalp")),
    ("shares that do not fit the genera", lambda s: s["skin_microbiome"]["share"]["nostril"].pop()),
    ("a score range upside down", lambda s: s["studies"]["1806"]["global_score"].update(low=40)),
    ("more persons than MF patients", lambda s: s["persons"].update(in_2230_and_1947=50)),
])
def test_check_spec_catches(what, change):
    assert _broken(change), what


def test_a_problem_names_the_place_not_the_value():
    problems = _broken(lambda s: _set_key(s["studies"]["2230"]["patients"], "MF", "903_XY"))
    problems += _broken(lambda s: s["studies"]["2230"]["stages"].append("903_XY"))
    assert problems and not any("903" in p or "XY" in p for p in problems)


def test_the_whole_text_is_searched_comments_too(tmp_path):
    text = Path(M.SPEC_FILE).read_text(encoding="utf-8")
    bad = tmp_path / "spec.toml"
    bad.write_text(text + "\n# from 12_AB, sample DS01NBD123, swab 9B10A3AC5, on 2024-03-01, see list.xlsx\n",
                   encoding="utf-8")
    problems = M.check_spec_file(str(bad))
    assert len(problems) == 5
    assert not any(x in p for p in problems for x in ("12_AB", "NBD123", "9B10A3AC5", "2024", "list"))


def test_the_generator_refuses_a_spec_that_breaks_the_rules(tmp_path):
    spec = copy.deepcopy(M.load_spec())
    spec["studies"]["2230"]["patients"]["MF"] = 31
    with pytest.raises(ValueError):
        M.make_demo_drive(str(tmp_path), spec)
    assert not any(tmp_path.iterdir())                            # nothing written
