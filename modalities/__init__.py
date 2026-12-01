"""
modalities -- one file per modality; the dashboard finds them here.

A modality is what a data file on the drive holds (microbiome, energy metabolites, ceramides ...). Every module in
this folder whose name does not start with '_' defines

    MODALITY = Modality(...)

with what the rest of the dashboard needs to know about it:

    name, label         the modality in the drive list on Data setup ('energy', 'Energy metabolism')
    recognise(head)     the first rows of a sheet (text, no header) -> why it is this modality, '' if it is not
    looks_for           what recognise looks for, in words (for files that nothing recognises)
    parts               the choices of the 'part' column (e.g. blister / plasma); ('-',) when there is one
    part_of(text)       the part from the folder and file name, when there are several
    locations           (location, regex) pairs: name words that pair a data file with its metadata file
    load(items, ctx)    the chosen files of this modality -> Loaded(datasets, status, notes, flags)
    sample_ids(item, ctx)   the sample ids of one file (to pick its metadata file); default: its sample id column
    views               the dataset(s) it gives, one page each (View: key, label, short name, chip colour, page)
    order               place in the recognition order, the navigation and the overview (low first)

Data setup, the drive scan, the overview, the literature check and the navigation read this registry; adding a
modality is adding a file here (modalities/README.md). Modules are imported on first use, so a modality module may
import the loaders (which import datasets.py) at its top.
"""
from __future__ import annotations

import importlib
import importlib.util
import pkgutil
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

UNKNOWN = "unknown"
UNKNOWN_LABEL = "skip (not recognised)"
CHIP_COLOURS = ("blue", "green", "orange", "red", "violet", "gray", "rainbow", "primary")
KINDS = ("compositional", "abundance")


@dataclass(frozen=True)
class View:
    """One dataset of a modality, with its page."""
    key: str                       # dataset name: datasets dict key, literature modality, page url ('skin')
    label: str                     # dataset label and status line on Data setup ('Skin microbiome')
    short: str                     # short name in the overview ('Skin')
    kind: str = "abundance"        # 'compositional' (shares) | 'abundance' (concentrations, measurements)
    colour: str = "gray"           # chip colour on Data setup (a streamlit markdown colour)
    title: str = ""                # page title (default: label)
    page: str = ""                 # 'module:function' that renders the page; '' = the shared page of its kind
    ids_from_metadata: bool = False   # its sample ids are the metadata's own sample ids (microbiome)
    default_site: str = "lesional"    # site of a literature finding that names none
    draft: bool = False               # written before its data exists: its page is listed only once it is loaded


@dataclass
class LoadContext:
    """What a loader gets from Data setup: the combined metadata and the (cached) readers."""
    meta_df: object = None         # combined metadata, one row per sample (None if combining failed)
    combined: object = None        # the same with the '_files' column (which file each row came from)
    rank: str = "species"
    read_full: Callable = None     # (path, sheet) -> the whole table as text, with header
    read_raw: Callable = None      # (path, sheet) -> the whole table as text, without header
    read_microbiome: Callable = None   # (path, sheet) -> (samples x taxa, notes) at `rank`


@dataclass
class Loaded:
    datasets: dict = field(default_factory=dict)
    status: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)
    flags: object = None           # DataFrame of metadata disagreements found while loading, or None


@dataclass(frozen=True)
class Modality:
    name: str
    label: str
    recognise: Callable
    load: Callable
    views: tuple
    looks_for: str = ""
    parts: tuple = ("-",)
    part_of: Callable | None = None
    locations: tuple = ()
    sample_ids: Callable | None = None
    order: int = 100


_REGISTRY: dict = {}
_DISCOVERED = False


# =============================================================== discovery
def _discover():
    global _DISCOVERED
    if _DISCOVERED:
        return
    _DISCOVERED = True
    for info in pkgutil.iter_modules([str(Path(__file__).parent)]):
        if not info.name.startswith("_"):
            _take(importlib.import_module(f"{__name__}.{info.name}"))


def _take(module):
    mod = getattr(module, "MODALITY", None)
    if not isinstance(mod, Modality):
        raise TypeError(f"{module.__name__} has no MODALITY = Modality(...)")
    register(mod)


def register(mod: Modality):
    """Add (or replace) a modality."""
    _REGISTRY[mod.name] = mod


def unregister(name: str):
    _REGISTRY.pop(name, None)


def load_file(path) -> Modality:
    """Import a modality module from a file outside this folder and register it (tests, trying one out)."""
    path = Path(path)
    spec = importlib.util.spec_from_file_location(f"{__name__}._external_{path.stem}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    _take(module)
    return module.MODALITY


# =============================================================== lookups
def modalities() -> list:
    """All modalities, in their order."""
    _discover()
    return sorted(_REGISTRY.values(), key=lambda m: (m.order, m.name))


def get(name: str) -> Modality | None:
    _discover()
    return _REGISTRY.get(name)


def views() -> list:
    """All datasets of all modalities, in order."""
    return [v for m in modalities() for v in m.views]


def page_views(loaded=()) -> list:
    """The views that get a page: every view that is not a draft, and a draft once its dataset is loaded."""
    return [v for v in views() if not v.draft or v.key in set(loaded)]


def view(key: str) -> View | None:
    return next((v for v in views() if v.key == key), None)


def view_keys() -> tuple:
    return tuple(v.key for v in views())


def label(key: str) -> str:
    v = view(key)
    return v.label if v else key


def short(key: str) -> str:
    v = view(key)
    return v.short if v else key


def colour(key: str) -> str:
    v = view(key)
    return v.colour if v else "gray"


def title(key: str) -> str:
    v = view(key)
    return (v.title or v.label) if v else key


def modality_of(key: str) -> Modality | None:
    return next((m for m in modalities() if any(v.key == key for v in m.views)), None)


def metadata_id_views() -> tuple:
    """Datasets whose sample ids are the metadata's own ids (their patients are the metadata's subjects)."""
    return tuple(v.key for v in views() if v.ids_from_metadata)


def choices() -> dict:
    """name -> label of every modality, and 'unknown' (skip) last: the modality column on Data setup."""
    return {**{m.name: m.label for m in modalities()}, UNKNOWN: UNKNOWN_LABEL}


def parts(name: str) -> list:
    m = get(name)
    return list(m.parts) if m else ["-"]


# =============================================================== recognising files
def recognise(head) -> tuple[str, str]:
    """(modality name, why) of a sheet's first rows; the first modality (in order) that recognises it wins."""
    for m in modalities():
        why = m.recognise(head)
        if why:
            return m.name, why
    return UNKNOWN, ""


def not_recognised_text() -> str:
    found = [m.looks_for for m in modalities() if m.looks_for]
    return "no " + (", ".join(found[:-1]) + " or " + found[-1] if len(found) > 1 else "".join(found)) + " found"


def part_of(name: str, text: str) -> str:
    m = get(name)
    if m is None:
        return "-"
    if m.part_of is None:
        return m.parts[0]
    return m.part_of(text)


def location(text: str) -> str:
    """The location word of a file name (skin / gut / blister / plasma ...), from the modalities' locations."""
    low = str(text).lower()
    for m in modalities():
        for loc, rx in m.locations:
            if re.search(rx, low):
                return loc
    return ""


def table_sample_ids(df) -> set:
    """The sample ids (lower case) of a table with a sample id column (LCAB_ID / sample_id ...)."""
    import datasets as DS
    norm = [re.sub(r"[\s\-]+", "_", str(c).strip().lower()) for c in df.columns]
    col = next((df.columns[norm.index(c)] for c in DS.ID_COLUMNS if c in norm), None)
    if col is None:
        return set()
    return {v for v in df[col].fillna("").astype(str).str.strip().str.lower() if v and v != "nan"}


def sample_ids(item: dict, ctx: LoadContext) -> set:
    m = get(item["modality"])
    if m is not None and m.sample_ids is not None:
        return m.sample_ids(item, ctx)
    return table_sample_ids(ctx.read_full(item["path"], item["sheet"]))


# =============================================================== check
def check() -> list:
    """Every way the registered modalities break the rules (unique names and keys, known kinds and colours,
    pages that exist)."""
    problems, seen = [], {}
    mods = modalities()
    for m in mods:
        if not re.fullmatch(r"[a-z][a-z0-9_]*", m.name) or m.name == UNKNOWN:
            problems.append(f"modality {m.name!r}: the name is lower-case letters, digits and '_' (not 'unknown')")
        if not m.views:
            problems.append(f"modality {m.name!r}: no views")
        if len(m.parts) > 1 and m.part_of is None:
            problems.append(f"modality {m.name!r}: several parts but no part_of")
        for v in m.views:
            if v.key in seen:
                problems.append(f"view {v.key!r} of {m.name!r} is also a view of {seen[v.key]!r}")
            seen[v.key] = m.name
            if not re.fullmatch(r"[a-z][a-z0-9_]*", v.key):
                problems.append(f"view {v.key!r}: the key is lower-case letters, digits and '_'")
            if v.kind not in KINDS:
                problems.append(f"view {v.key!r}: kind {v.kind!r} is not one of {KINDS}")
            if v.colour not in CHIP_COLOURS:
                problems.append(f"view {v.key!r}: colour {v.colour!r} is not one of {CHIP_COLOURS}")
            if not v.page and v.kind != "abundance":
                problems.append(f"view {v.key!r}: only an 'abundance' view can use the shared page; give a page")
            if v.page and not re.fullmatch(r"[\w.]+:\w+", v.page):
                problems.append(f"view {v.key!r}: page {v.page!r} is not 'module:function'")
    return problems


def page_function(v: View) -> Callable:
    """The function that renders the page of a view (imports streamlit: only for the app)."""
    if v.page:
        module, func = v.page.split(":")
        return getattr(importlib.import_module(module), func)
    from views import _omics
    return _omics.page(v.key, v.title or v.label)
