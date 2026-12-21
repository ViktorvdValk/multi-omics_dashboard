"""persist_widget_state (views/_common.py) writes widget values back into st.session_state on every run. Streamlit
forbids that for buttons: the app then stops with "Values for the widget with key ... cannot be set" when the
button is drawn. This test reads the source of every page and checks that each button key is skipped."""
import ast
import pathlib

from views._common import is_transient_key

ROOT = pathlib.Path(__file__).resolve().parents[1]
BUTTONS = {"button", "download_button", "form_submit_button"}


def _example_key(node):
    """A key as it looks at run time: f-string parts filled in with a placeholder."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.JoinedStr):
        return "".join(v.value if isinstance(v, ast.Constant) else "x1" for v in node.values)
    return None


def _button_keys():
    for path in sorted(list(ROOT.glob("*.py")) + list((ROOT / "views").glob("*.py"))):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr in BUTTONS:
                for kw in node.keywords:
                    if kw.arg == "key":
                        yield f"{path.relative_to(ROOT)}:{node.lineno}", _example_key(kw.value)


def test_every_button_key_is_skipped():
    keys = list(_button_keys())
    assert keys, "no button keys found: the scan is broken"
    missed = [f"{where} key={key!r}" for where, key in keys if key is not None and not is_transient_key(key)]
    assert not missed, ("buttons whose key persist_widget_state would write back; add the key or its pattern to "
                        "the _TRANSIENT_* lists in views/_common.py:\n" + "\n".join(missed))


def test_ordinary_widgets_are_kept():
    for key in ("cfg_part_x1", "skin_metric", "int_blocks", "drive_path"):
        assert not is_transient_key(key)
