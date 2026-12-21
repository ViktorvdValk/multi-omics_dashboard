"""requirements-lock.txt (what 'Start dashboard.cmd' installs with pip) must hold the versions of uv.lock (what the
tests and the uv environment use). After 'uv lock' or 'uv add', regenerate it with
    uv export --frozen --no-hashes --no-dev --no-emit-project -o requirements-lock.txt"""
import pathlib
import re
import tomllib

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _norm(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def test_requirements_lock_matches_uv_lock():
    lock = tomllib.loads((ROOT / "uv.lock").read_text(encoding="utf-8"))
    locked = {(_norm(p["name"]), p["version"]) for p in lock["package"] if "version" in p}
    pins = []
    for line in (ROOT / "requirements-lock.txt").read_text(encoding="utf-8").splitlines():
        m = re.match(r"^([A-Za-z0-9_.-]+)==([^\s;]+)", line)
        if m:
            pins.append((_norm(m.group(1)), m.group(2)))
    assert pins, "requirements-lock.txt has no pinned packages"
    stale = [f"{n}=={v}" for n, v in pins if (n, v) not in locked]
    assert not stale, "requirements-lock.txt is out of date with uv.lock (regenerate it, see the top of this file): " + ", ".join(stale)

    project = next(p for p in lock["package"] if p.get("source", {}).get("virtual") == ".")
    pinned = {n for n, _ in pins}
    missing = [d["name"] for d in project.get("dependencies", []) if _norm(d["name"]) not in pinned]
    assert not missing, "dependencies missing from requirements-lock.txt: " + ", ".join(missing)
