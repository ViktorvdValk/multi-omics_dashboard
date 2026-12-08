"""Data setup: load any subset of the modalities, match patients and line up the timepoints."""
from __future__ import annotations

import hashlib
import io
import os
import tempfile

from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

import datasets as DS
import discovery as D
import load_studies as L
import loading_notes as LN
import modalities as R
import overview as O
from ceramide_loader import ceramide_dataset
from energy_loader import energy_dataset
from views import _common as C

APP_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TIMEPOINT_MAP_FILE = os.path.join(APP_DIR, "timepoint_map.csv")     # your choices in the table are kept here

# Defaults (edit here, or set the environment variables before starting the app).
# Real data lives under /workspace/microbiome_analysis; defaults point there so the app
# loads out of the box. Override with the env vars (MULTIOMICS_*) if your paths differ.
WORKSPACE = "/workspace/microbiome_analysis"
DEFAULTS = {
    "cfg_root": os.environ.get("MULTIOMICS_DATA_ROOT", str(L.DATA_ROOT) if L.DATA_ROOT.is_dir() else ""),
    "cfg_rank": "species",
    "cfg_cer": os.environ.get("MULTIOMICS_CERAMIDES", f"{WORKSPACE}/ceramides/ceramides_all_long_v3.csv"),
    "cfg_blister": os.environ.get("MULTIOMICS_ENERGY_BLISTER",
                                  f"{WORKSPACE}/energy_metabolism/CHDR1806_SKAAL_METABOLOMICS_BLISTER_20261029_v1.xlsx"),
    "cfg_plasma": os.environ.get("MULTIOMICS_ENERGY_PLASMA",
                                 f"{WORKSPACE}/energy_metabolism/CHDR1806_SKAAL_METABOLOMICS_PLASMA_20261029_v1.xlsx"),
    # THE metadata file: the only source of group, severity, PASI, scores, skin type and body site (all modalities)
    "cfg_metaclin": os.environ.get("MULTIOMICS_METADATA") or os.environ.get(
        "MULTIOMICS_CLINICAL", f"{WORKSPACE}/meta_data_all/meta_data_all_complete.csv"),
}


@st.cache_data(show_spinner=False)
def _load_microbiome(root, rank, metadata):
    return L.load_studies(rank=rank, data_root=root, metadata_path=metadata or None)


def read_table(source) -> pd.DataFrame:
    """Tab-, semicolon- or comma-separated text, or Excel, from a path or an uploaded file. Everything is read
    as text; numbers (decimal comma or point) are converted later."""
    name = (source if isinstance(source, str) else source.name).lower()
    if name.endswith((".xlsx", ".xls")):
        return pd.read_excel(source, dtype=str)
    if isinstance(source, str):
        with open(source, "rb") as fh:
            data = fh.read()
    else:
        data = source.getvalue()
    text = data.decode("utf-8-sig", errors="replace")
    header = text.split("\n", 1)[0]
    sep = "\t" if "\t" in header else ";" if ";" in header else ","
    return pd.read_csv(io.StringIO(text), sep=sep, dtype=str)


def _saved_map():
    try:
        return pd.read_csv(TIMEPOINT_MAP_FILE, dtype=str)
    except (OSError, ValueError):
        return None


def _metadata_path(source, root, legacy=None):
    """The one metadata file: the given path or upload, else (legacy) the microbiome metadata argument, else
    meta_data_all_complete.csv (or the older names) in the sequencing folder. None if there is none.
    An upload is written to a temporary file, which load_bundle deletes again when loading is done."""
    if source is not None and not isinstance(source, str):            # an uploaded file -> a temporary file
        suffix = os.path.splitext(source.name)[1] or ".csv"
        with tempfile.NamedTemporaryFile("wb", suffix=suffix, delete=False) as fh:
            fh.write(source.getvalue())
        return fh.name
    for given in (source, legacy):
        if given:
            return str(given)
    if root:
        try:
            return str(L.find_metadata(L.Path(root), None))
        except FileNotFoundError:
            return None
    return None


def load_bundle(root, metadata, rank, ceramide_source, blister_source, plasma_source, metaclin_source=None,
                saved_map=None) -> dict:
    """Each modality loads on its own: one failing or missing modality never blocks the others. All metadata
    (group, severity, PASI, global / local severity, skin type, body site) comes from ONE metadata file:
    metaclin_source, else `metadata`, else the one in the sequencing folder.
    An uploaded metadata file exists on disk only while loading (the microbiome loader reads a path): it is deleted
    afterwards, also when loading fails, and the bundle keeps its content in memory."""
    given = lambda s: s is not None and s != ""
    upload = metaclin_source if given(metaclin_source) and not isinstance(metaclin_source, str) else None
    meta_file = _metadata_path(metaclin_source if given(metaclin_source) else None, root, metadata)
    try:
        label = upload.name if upload is not None else meta_file
        bundle = _load_bundle(root, rank, meta_file, label, ceramide_source, blister_source, plasma_source, saved_map)
        if upload is not None and bundle["metadata_file"] is not None:
            bundle["metadata_file"] = DS.read_metadata_file(meta_file)       # in memory: the file is deleted below
            bundle["metadata_label"] = upload.name
        return bundle
    finally:
        if upload is not None and meta_file:
            try:
                os.remove(meta_file)
            except OSError:
                pass


def _load_bundle(root, rank, meta_file, meta_label, ceramide_source, blister_source, plasma_source, saved_map) -> dict:
    datasets, status, notes = {}, {}, []
    given = lambda s: s is not None and s != ""
    ref = None
    if meta_file:
        try:
            ref = DS.load_metadata_reference(meta_file)
            notes += [n.replace(str(meta_file), str(meta_label)) for n in ref.notes]
            status["Metadata file"] = f"loaded: {meta_label} ({len(ref.rows)} rows, {len(ref.patients)} patients)"
        except Exception as exc:
            status["Metadata file"] = f"not loaded: {exc}"
    else:
        status["Metadata file"] = "no metadata file given: group, severity and scores will be missing"
    if root:
        try:
            if not meta_file:
                raise FileNotFoundError("the microbiome needs the metadata file (sample ids, sites, timepoints)")
            mat, md, n = _load_microbiome(root, rank, meta_file)
            datasets.update(DS.microbiome_datasets(mat, md, n))
            for key in ("skin", "gut"):
                status[R.label(key)] = "loaded" if key in datasets else f"no {key} samples in the metadata"
        except Exception as exc:                                    # show the reason, keep going
            status[R.label("skin")] = status[R.label("gut")] = f"not loaded: {exc}"
    else:
        status[R.label("skin")] = status[R.label("gut")] = "no sequencing folder given"
    if given(ceramide_source):
        try:
            datasets["ceramides"] = ceramide_dataset(read_table(ceramide_source))
            status[R.label("ceramides")] = "loaded"
        except Exception as exc:
            status[R.label("ceramides")] = f"not loaded: {exc}"
    else:
        status[R.label("ceramides")] = "no file given"
    energy = {site: src for site, src in (("blister", blister_source), ("plasma", plasma_source)) if given(src)}
    if energy:
        try:
            datasets["energy"] = energy_dataset({site: read_table(src) for site, src in energy.items()})
            status[R.label("energy")] = "loaded (" + " and ".join(energy) + ")"
        except Exception as exc:
            status[R.label("energy")] = f"not loaded: {exc}"
    else:
        status[R.label("energy")] = "no file given"
    tmap = None
    if datasets:
        notes += DS.harmonise(datasets, ref)
        tmap = DS.timepoint_map(datasets, saved_map, ref)
        notes += DS.apply_timepoint_map(datasets, tmap, ref)
    for ds in datasets.values():
        notes += ds.notes
    return {"datasets": datasets, "status": status, "notes": notes, "tmap": tmap, "rank": rank,
            "metadata_file": meta_file if ref is not None else None, "metadata_ref": ref}


def score_check(datasets: dict, metadata_file) -> pd.DataFrame:
    """Every sample of every dataset: how it was matched to the metadata file, the local and global severity
    written in the matched metadata row, and the value the app uses, so a wrong reading shows up at once."""
    m = DS.read_metadata_file(metadata_file)
    m.index = pd.MultiIndex.from_arrays([m["study"].map(DS.norm_study),
                                         m["sample_id"].astype(str).str.strip() if "sample_id" in m else ""])
    m = m[~m.index.duplicated()]
    rows = []
    for name, ds in datasets.items():
        md = ds.md
        match = (ds.metadata_match if ds.metadata_match is not None
                 else pd.DataFrame({"matched by": "no metadata file", "metadata sample": ""}, index=md.index))
        meta_sample = match["metadata sample"].reindex(md.index).fillna("").astype(str)
        file = m.reindex(pd.MultiIndex.from_arrays([md["study"].astype(str), meta_sample]))
        for c in ("local_severity", "global_severity"):
            raw = file[c] if c in file else pd.Series(np.nan, index=file.index)
            src = c.replace("_", " ") + " from"
            source = (match[src].reindex(md.index).fillna("").astype(str) if src in match
                      else pd.Series("", index=md.index))
            rows.append(pd.DataFrame({
                "dataset": ds.label, "study": md["study"].values, "sample": md["sample"].values,
                "patient": md["patient"].str.split("|").str[-1].values,
                "site (app)": md["site"].values, "timepoint (app)": md["timepoint"].astype(object).values,
                "matched by": match["matched by"].reindex(md.index).values, "metadata sample": meta_sample.values,
                "timepoint (file)": file["timepoint"].values if "timepoint" in file else np.nan,
                "lesion_status (file)": file["lesion_status"].values if "lesion_status" in file else np.nan,
                "score": c, "in file": raw.values, "used": pd.to_numeric(md[c], errors="coerce").values,
                "used comes from": source.values}))
    tab = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
    if len(tab):
        num = DS.to_number(tab["in file"])
        differs = num.notna() & ~np.isclose(num.fillna(0), tab["used"].fillna(np.inf))
        # the differences the caption calls expected are not counted: a local severity is kept for lesional
        # samples only, and a 0 global severity of a patient's non-lesional row (skin, nostril, blister, plasma,
        # gut ...) is ignored when the lesional rows of the visit have a score: it takes the visit's score
        expected = (((tab["score"] == "local_severity") & tab["site (app)"].ne("lesional"))
                    | ((tab["score"] == "global_severity") & num.eq(0) & tab["used"].gt(0)
                       & ~tab["site (app)"].isin(["lesional", "healthy"])))
        tab["differs"] = differs & ~expected
    return tab


def _score_check(bundle):
    path = bundle.get("metadata_file")
    datasets = bundle["datasets"]
    # `path` may be a DataFrame (in-memory combined metadata) or a file path; test emptiness, not truthiness
    have_meta = (path is not None) and (not (isinstance(path, pd.DataFrame) and path.empty))
    if not have_meta or not datasets:
        return
    try:
        tab = score_check(datasets, path)
    except Exception as exc:                                  # a check must never block the page
        st.caption(f"Metadata check not available: {exc}")
        return
    n_diff = int(tab["differs"].sum()) if len(tab) else 0
    path_label = bundle.get("metadata_label") or ("the combined metadata (in memory)" if isinstance(path, pd.DataFrame)
                                                  else str(path))
    with st.expander(f"Check every sample against the metadata file ({n_diff} difference(s))", expanded=n_diff > 0):
        st.caption(f"File: {path_label}. 'matched by' says how the sample was matched to a metadata row: by sample id, or "
                   f"by patient + site + timepoint (+ lesion number); 'patient + timepoint' means only the visit was "
                   f"found (global severity, no local severity). 'in file' is the value written in the matched row, "
                   f"'used' the value in the plots and tests. Expected differences, not counted: a local severity is "
                   f"only kept for lesional samples; healthy volunteers have global severity 0; a row without its own "
                   f"global severity takes the value of the same patient at the same study and timepoint; a 0 on a "
                   f"non-lesional row is ignored when the lesional rows of that visit have a score. 'used comes from' "
                   f"names the metadata file(s) the used value was read from: this sample's own row, or the rows of "
                   f"its visit.")
        only = st.checkbox("Only rows that differ", value=n_diff > 0, key="chk_only")
        c1, c2 = st.columns(2)
        score = c1.radio("Score", ["local_severity", "global_severity"], horizontal=True, key="chk_score")
        which = c2.selectbox("Dataset", ["all"] + sorted(tab["dataset"].unique()), key="chk_dataset")
        show = tab[(tab["score"] == score) & ((tab["dataset"] == which) | (which == "all"))]
        C.table(show[show["differs"]] if only else show)


def _clear_results():
    for k in [k for k in st.session_state if str(k).endswith(("_analysis", "_results", "_result"))]:
        del st.session_state[k]


def _use_demo():
    import make_demo_data
    folder = st.session_state.get("demo_dir") or make_demo_data.main(tempfile.mkdtemp(prefix="multiomics_demo_"))
    st.session_state.update(demo_dir=folder, cfg_root=folder, cfg_rank="genus",
                            cfg_cer=os.path.join(folder, "ceramides_long.csv"),
                            cfg_blister=os.path.join(folder, "energy_blister.txt"),
                            cfg_plasma=os.path.join(folder, "energy_plasma.txt"),
                            cfg_metaclin=os.path.join(folder, "meta_data_all3_new.csv"), _load_now=True,
                            cfg_data_mode="manual")


def render():
    st.title("Data setup")
    for k, v in DEFAULTS.items():
        st.session_state.setdefault(k, v)
    st.session_state.setdefault("cfg_drive", D.DEFAULT_DRIVE)
    st.session_state.setdefault("cfg_data_mode", "drive")
    if st.session_state["cfg_data_mode"] == "manual":
        st.button("Back to automatic loading from the data drive", on_click=_set_mode, args=("drive",))
        st.caption("Manual loading: give the paths (or upload the files) below and press Load data.")
        _render_manual()
    else:
        _render_drive()
        st.button("Manual loading (paths or uploads)", on_click=_set_mode, args=("manual",),
                  help="The V1 loader: one sequencing folder, one ceramide table, the energy files and one "
                       "metadata file, given by path or upload.")
    bundle = st.session_state.get("bundle")
    if bundle:
        _bundle_sections(bundle)


# =============================================================== V2: automatic loading from the data drive
# The combined metadata is kept in memory only (downloadable on Data setup): no metadata file is written.


def _mtime(path) -> float:
    try:
        return os.path.getmtime(path)
    except OSError:
        return 0.0


@st.cache_data(show_spinner="Scanning the data drive ...")
def _scan(drive, token):
    return D.scan(drive)


@st.cache_data(show_spinner=False)
def _read_microbiome(path, sheet, rank, mtime):
    return L.read_biotaviz(D.read_raw(path, sheet), rank, os.path.basename(path))


@st.cache_data(show_spinner=False)
def _read_full(path, sheet, mtime):
    return D.read_full(path, sheet)


@st.cache_data(show_spinner=False)
def _meta_values(path, mtime):
    return D.cell_values(path)


def _context(rank, meta_df=None, combined=None) -> R.LoadContext:
    """The cached readers (and the combined metadata) for the modalities' loaders."""
    return R.LoadContext(meta_df=meta_df, combined=combined, rank=rank,
                         read_full=lambda path, sheet: _read_full(path, sheet, _mtime(path)),
                         read_raw=lambda path, sheet: D.read_raw(path, sheet),
                         read_microbiome=lambda path, sheet: _read_microbiome(path, sheet, rank, _mtime(path)))


def _item_ids(item, rank) -> set:
    """The sample ids of a data file (lower case), as its modality reads them (default: its sample id column)."""
    try:
        return R.sample_ids(item, _context(rank))
    except Exception:
        return set()


def match_metadata(chosen, studies, rank):
    return D.match_metadata(chosen, studies, lambda it: _item_ids(it, rank),
                            lambda p: _meta_values(p, _mtime(p)))


@st.cache_data(show_spinner=False)
def _combine(files):
    return D.combine_metadata([(p, study) for p, study, _ in files])


def _uid(item) -> str:
    return hashlib.md5(item["id"].encode()).hexdigest()[:10]


def _item_settings(item) -> dict:
    """The item with the modality / part chosen in the list (widgets keep their value across pages)."""
    u = _uid(item)
    mod = st.session_state.get(f"cfg_mod_{u}", item["modality"])
    parts = R.parts(mod)
    part = st.session_state.get(f"cfg_part_{u}", item["part"] if item["part"] in parts else parts[0])
    return {**item, "modality": mod, "part": part if part in parts else parts[0]}


def load_bundle_drive(items: list, metadata_files: list, rank: str, saved_map=None) -> dict:
    """V2: load the chosen data files of the drive with the combined metadata of their studies (one metadata file
    per data file of those studies, see discovery.match_metadata; kept in memory only).
    items: dicts from discovery.scan (modality / part as chosen); metadata_files: [(path, study)]."""
    datasets, status, notes = {}, {}, []
    disc = pd.DataFrame()
    ref, combined, meta_df = None, None, None                       # meta_df stays None if combining fails
    try:
        combined, disc, mnotes = _combine(tuple((str(p), s, _mtime(p)) for p, s in metadata_files))
        notes += mnotes
        # Only the metadata files of the drive are used: a data-file sample without a metadata row is reported
        # (loading notes) and left out; it is never filled in from another file.
        # Pass the combined frame in memory to the downstream loaders — no file on disk is needed.
        meta_df = combined.drop(columns=["_files"], errors="ignore").copy()
        ref = DS.load_metadata_reference(combined)          # with each row's metadata file (timepoint proposal)
        notes += ref.notes
        status["Metadata"] = (f"{len(metadata_files)} file(s) combined ("
                              + ", ".join(os.path.basename(p) for p, _ in metadata_files)
                              + f"): {len(meta_df)} samples, {len(ref.patients)} patients")
    except Exception as exc:
        status["Metadata"] = f"not loaded: {exc}"
    by_mod = {}
    for it in items:
        by_mod.setdefault(it["modality"], []).append(it)
    ctx = _context(rank, meta_df, combined)
    for mod in R.modalities():                                     # every modality loads its own files (modalities/)
        if not by_mod.get(mod.name):
            continue
        try:
            got = mod.load(by_mod[mod.name], ctx)
        except Exception as exc:                                   # show the reason, keep going
            for v in mod.views:
                status[v.label] = f"not loaded: {exc}"
            continue
        datasets.update(got.datasets)
        status.update(got.status)
        notes += got.notes
        if got.flags is not None and len(got.flags):
            disc = pd.concat([disc, got.flags], ignore_index=True)
    tmap = None
    if datasets:
        notes += DS.harmonise(datasets, ref)
        tmap = DS.timepoint_map(datasets, saved_map, ref, one_metadata_file=False)   # one metadata file per data file
        notes += DS.apply_timepoint_map(datasets, tmap, ref)
    for ds in datasets.values():
        notes += ds.notes
    return {"datasets": datasets, "status": status, "notes": notes, "tmap": tmap, "rank": rank,
            "metadata_file": meta_df if ref is not None else None, "metadata_ref": ref,
            "discrepancies": disc, "source": "drive"}


def _toggle(ids, on):
    loaded = set(st.session_state.get("drive_loaded", []))
    loaded = loaded | set(ids) if on else loaded - set(ids)
    st.session_state["drive_loaded"] = sorted(loaded)


def _rescan():
    st.session_state["scan_token"] = st.session_state.get("scan_token", 0) + 1


def _render_drive():
    c1, c2, c3 = st.columns([3, 1.3, 1])
    c1.text_input("Data drive or folder", key="cfg_drive",
                  help="The folder that holds the study folders (CHDR1806_..., CHDR2230_...). Each has a 'metadata' and "
                       "a 'processed' folder. Default Z:\\ (or the environment variable MULTIOMICS_DRIVE).")
    c2.selectbox("Taxonomic rank", ["species", "genus", "family", "order", "class", "phylum"], key="cfg_rank")
    c3.write("")
    c3.button("Rescan", on_click=_rescan, help="Look for new or changed files.")
    studies, scan_notes = _scan(st.session_state["cfg_drive"].strip(), st.session_state.get("scan_token", 0))
    for n in scan_notes:
        st.warning(n)
    if not studies:
        return
    meta_files = [(str(p), stdy.study) for stdy in studies for p in stdy.metadata]
    items = [_item_settings(it) for stdy in studies for it in stdy.items]
    loaded = set(st.session_state.get("drive_loaded", []))
    chosen = [it for it in items if it["id"] in loaded and it["modality"] != R.UNKNOWN]
    rank = st.session_state["cfg_rank"]
    meta_used, meta_match, match_notes = match_metadata(chosen, studies, rank) if chosen else ([], pd.DataFrame(), [])
    used_paths = {p for p, _ in meta_used}
    st.caption(f"{len(studies)} study folder(s): " + ", ".join(f"{s.path.name}" for s in studies)
               + f". {len(meta_files)} metadata file(s), {len(items)} data file(s).")
    for stdy in studies:
        for n in stdy.notes:
            st.caption(f"⚠ {n}")
    with st.expander(f"Metadata files: {len(used_paths)} of {len(meta_files)} used for the loaded studies", expanded=False):
        st.caption("Every data file of the loaded studies (also of modalities that are not loaded) has ONE metadata "
                   "file: of the newest version of each file, one that holds sample ids of the data file, the most "
                   "similar name winning (study number, skin / gut / blister / plasma). These files are combined per "
                   "study, in memory, so that what one modality's metadata lacks comes from another's (matched on "
                   "patient, site and timepoint). No other metadata is looked for.")
        C.table(pd.DataFrame([{"used": "yes" if p in used_paths else "",
                               "study folder": Path(p).parent.parent.name if Path(p).parent.name.lower() == "metadata"
                               else Path(p).parent.name, "file": os.path.basename(p), "path": p}
                              for p, _ in meta_files]))
        if len(meta_match):
            st.markdown("**Metadata file per data file**")
            C.table(meta_match)
        for n in match_notes:
            st.caption(f"⚠ {n}")

    st.subheader("Data files")
    st.caption("The modality is recognised from the file's content; change it if it is wrong. Microbiome: skin or "
               "gut is taken from the metadata of every sample ('from metadata'); the file name is only checked "
               "against it. Nothing is loaded until you press Load.")
    recognised = [it["id"] for it in items if it["modality"] != R.UNKNOWN]
    n_new = sum(it["modality"] == R.UNKNOWN and not str(it["why"]).startswith("cannot read") for it in items)
    if n_new:
        st.info(f"{n_new} data file(s) are not recognised by any modality. A new modality? Hermes drafts a dataset "
                "card from the drive (`intake.py --write`, see intake/README.md); Claude then adds the modality "
                "(modalities/README.md). Until then these files are skipped.")
    b1, b2, _ = st.columns([1, 1, 4])
    b1.button("Load all", type="primary", on_click=_toggle, args=(recognised, True), disabled=not recognised)
    b2.button("Unload all", on_click=_toggle, args=([it["id"] for it in items], False), disabled=not loaded)
    widths = [0.7, 3.2, 1.9, 1.5, 2.4, 1]
    head = st.columns(widths)
    for col, title in zip(head, ["study", "file", "modality", "part", "recognised by", ""]):
        col.markdown(f"**{title}**")
    for it in items:
        u = _uid(it)
        row = st.columns(widths)
        row[0].write(it["study"])
        row[1].write(f"{it['modality folder'] + '/' if it['modality folder'] else ''}{it['file']}"
                     + (f"  \n*sheet {it['sheet']}*" if it["sheet"] else ""))
        st.session_state.setdefault(f"cfg_mod_{u}", it["modality"])
        modality_choices = R.choices()
        row[2].selectbox("modality", list(modality_choices), format_func=modality_choices.get, key=f"cfg_mod_{u}",
                         label_visibility="collapsed")
        parts = R.parts(it["modality"])
        if st.session_state.get(f"cfg_part_{u}") not in parts:
            st.session_state[f"cfg_part_{u}"] = it["part"] if it["part"] in parts else parts[0]
        row[3].selectbox("part", parts, key=f"cfg_part_{u}", label_visibility="collapsed", disabled=len(parts) == 1)
        row[4].caption(it["why"] or "-")
        on = it["id"] in loaded
        row[5].button("Unload" if on else "Load", key=f"btn_{u}", on_click=_toggle, args=([it["id"]], not on),
                      disabled=it["modality"] == R.UNKNOWN and not on, type="secondary" if on else "primary")

    signature = (tuple(sorted((it["id"], it["modality"], it["part"], _mtime(it["path"])) for it in chosen)),
                 tuple((p, _mtime(p)) for p, _ in meta_used), rank)
    bundle = st.session_state.get("bundle")
    if not chosen:
        if bundle is not None and bundle.get("source") == "drive":
            del st.session_state["bundle"]
            _clear_results()
        return
    if bundle is None or bundle.get("source") != "drive" or bundle.get("signature") != signature:
        with st.spinner(f"Loading {len(chosen)} file(s) ..."):
            bundle = load_bundle_drive(chosen, meta_used, rank, _saved_map())
        bundle["notes"] = match_notes + bundle["notes"]
        bundle["signature"] = signature
        st.session_state["bundle"] = bundle
        _clear_results()


def _set_mode(mode):
    st.session_state["cfg_data_mode"] = mode


def _render_manual():
    types = ["csv", "tsv", "txt", "xlsx"]
    c1, c2, c3 = st.columns(3)
    with c1:
        st.subheader("Microbiome (skin, gut)")
        st.text_input("Sequencing data folder", key="cfg_root")
        st.selectbox("Taxonomic rank", ["species", "genus", "family", "phylum"], key="cfg_rank")
    with c2:
        st.subheader("Ceramides")
        st.text_input("Ceramide table (path)", key="cfg_cer")
        cer_up = st.file_uploader("... or upload it", type=types, key="up_cer")
        st.caption("Long: study, subject, occ, location, ceramide, value. Or wide: one column per ceramide.")
    with c3:
        st.subheader("Energy metabolism (1806)")
        st.text_input("Blister-fluid file (path)", key="cfg_blister")
        bl_up = st.file_uploader("... or upload it", type=types, key="up_blister")
        st.text_input("Plasma file (path)", key="cfg_plasma")
        pl_up = st.file_uploader("... or upload it", type=types, key="up_plasma")
        st.caption("Columns: LCAB_ID, Subj_ID, Sampling_time, one column per metabolite. Decimal commas are fine.")
    # THE metadata file: sample ids, sites and timepoints of the microbiome, and all metadata of every dataset.
    with st.container():
        st.subheader("Metadata file")
        st.text_input("Metadata CSV (path)", key="cfg_metaclin",
                      help="Blank: meta_data_all_complete.csv in the sequencing data folder.")
        mc_up = st.file_uploader("... or upload it", type=types, key="up_metaclin")
        st.caption("The only source of group, stage / severity, PASI, global and local severity, skin type and body "
                   "site, for every dataset. Microbiome samples are its rows (sample_id); ceramide and energy samples "
                   "are matched to its rows by sample id, or by patient, site, timepoint and lesion number.")
    b1, b2 = st.columns([1, 3])
    load = b1.button("Load data", type="primary")
    b2.button("Try with synthetic demo data", on_click=_use_demo)
    if load or st.session_state.pop("_load_now", False):
        pick = lambda up, key: up if up is not None else st.session_state[key].strip()
        with st.spinner("Loading ..."):
            st.session_state["bundle"] = load_bundle(
                st.session_state["cfg_root"].strip(), "", st.session_state["cfg_rank"],
                pick(cer_up, "cfg_cer"), pick(bl_up, "cfg_blister"), pick(pl_up, "cfg_plasma"),
                pick(mc_up, "cfg_metaclin"),
                None if st.session_state.get("demo_dir") == st.session_state["cfg_root"].strip() else _saved_map())
        _clear_results()


def _overview_section(datasets):
    """What is loaded, at a glance: a card per study, patients per study / group / modality, and how many
    patients have each combination of modalities (the size of an integrated analysis)."""
    cards = O.study_cards(datasets)
    if not cards:
        return
    st.subheader("Loaded data at a glance")
    for start in range(0, len(cards), 4):
        row = cards[start:start + 4]
        for col, c in zip(st.columns(4), row):
            with col.container(border=True):
                st.markdown(f"**{c['study']}** · {c['disease']}")
                st.caption(" · ".join(f"{g} {n}" for g, n in c["groups"].items()) + f" · {c['samples']} samples"
                           + (f"  \n{', '.join(c['timepoints'])}" if c["timepoints"] else ""))
                st.markdown(" ".join(f":{R.colour(m)}-background[{R.short(m)}]"
                                     for m in c["modalities"]))
    count, hover = O.coverage(datasets)
    tab = O.overlap(datasets)
    left, right = st.columns([5, 6])
    with left:
        C.plot(O.coverage_figure(count, hover), key="overview_coverage")
    with right:
        C.plot(O.overlap_figure(tab), key="overview_overlap")
    st.caption("Patients: study + patient number (a person in two studies counts once per study). The matrix "
               "counts patients with at least one sample (hover: per timepoint and site); the bars count patients "
               "with exactly that combination of modalities, which is what an integrated analysis can pair.")


def _bundle_sections(bundle):
    if bundle.get("datasets"):
        _overview_section(bundle["datasets"])
    st.subheader("Status")
    C.table(pd.DataFrame([{"modality": k, "status": v} for k, v in bundle["status"].items()]))
    disc = bundle.get("discrepancies")
    if disc is not None and bundle.get("source") == "drive":
        disc = disc[disc["kind"].ne(D.LINK)]           # patient ids linked across files are matches (loading notes)
        if len(disc):
            with st.expander(f"Metadata discrepancies ({len(disc)})", expanded=True):
                st.caption("Where metadata files disagree, the file in the study's own CHDR folder wins (if its files "
                           "agree among themselves); otherwise the value is left missing. 'used' is the value the "
                           "dashboard uses; 'values' every value found, with its file.")
                c1, c2 = st.columns(2)
                kinds = c1.multiselect("Kind", sorted(disc["kind"].unique()), key="disc_kind")
                fields = c2.multiselect("Field", sorted(disc["field"].unique()), key="disc_field")
                show = disc[(disc["kind"].isin(kinds) | (not kinds)) & (disc["field"].isin(fields) | (not fields))]
                C.table(show)
                st.download_button("Download the list (CSV)", disc.to_csv(index=False), "metadata_discrepancies.csv",
                                   key="disc_dl")
        meta_df_dl = bundle.get("metadata_file")
        if meta_df_dl is not None and isinstance(meta_df_dl, pd.DataFrame):
            st.download_button("Download the combined metadata (CSV)", meta_df_dl.to_csv(index=False).encode(),
                               "combined_metadata.csv", key="meta_dl")
    datasets = bundle["datasets"]
    if not datasets:
        return

    st.subheader("Timepoints")
    st.caption("Samples of different modalities are matched on study, patient and timepoint. Every file has its "
               "own labels, so each label is assigned to baseline, mid, mid2, follow-up or follow-up2 here (mid2 / "
               "follow-up2: a second visit after mid / follow-up, kept apart). The proposal takes the "
               "earliest label of a study as baseline and the latest as follow-up: check it, especially where a "
               "file has only two of three visits. A blank or 'nvt' label counts as baseline.")
    # the metadata rows cover several timepoints and are matched to the microbiome labels above; they are not
    # shown here (only the actual data-file labels are)
    shown = bundle["tmap"][~bundle["tmap"]["dataset"].eq("Metadata file")] if "dataset" in bundle["tmap"].columns \
            else bundle["tmap"]
    edited = st.data_editor(
        shown, hide_index=True, key="tp_editor", disabled=["dataset", "study", "label in file", "samples"],
        column_config={"timepoint": st.column_config.SelectboxColumn("timepoint", options=DS.CANONICAL_TIMEPOINTS,
                                                                     required=True)}, **C.STRETCH_DF)
    if st.button("Apply timepoint mapping", disabled=edited.equals(shown)):
        # keep the metadata rows (the fallback for unmatched labels) alongside the edited data-file rows
        meta = bundle["tmap"][bundle["tmap"]["dataset"].eq("Metadata file")] if "dataset" in bundle["tmap"].columns \
               else bundle["tmap"].iloc[0:0]
        bundle["tmap"] = pd.concat([edited.reset_index(drop=True), meta.reset_index(drop=True)], ignore_index=True)
        bundle["tp_notes"] = DS.apply_timepoint_map(datasets, bundle["tmap"], bundle.get("metadata_ref"))
        if st.session_state.get("demo_dir") != st.session_state["cfg_root"].strip():
            try:
                bundle["tmap"].to_csv(TIMEPOINT_MAP_FILE, index=False)
            except OSError:
                pass
        _clear_results()
        st.rerun()

    st.subheader("Patients per study, timepoint and modality")
    C.table(DS.coverage(datasets))
    _score_check(bundle)
    notes = bundle["notes"] + bundle.get("tp_notes", [])
    check, _ = LN.split(notes)
    if check:
        with st.expander(f"To check after loading ({len(check)})", expanded=True):
            st.caption("Data left out, values that disagree, something not found: worth a look in the data or the "
                       "metadata file.")
            for n in check:
                st.write("•", n)
    elif notes:
        st.caption("Loaded without anything to check.")
    if notes:
        with st.expander(f"All loading notes ({len(notes)})", expanded=False):
            st.caption("Every step of the loading, also the ones that went as they should (loading_notes.py says "
                       "which are routine).")
            for n in notes:
                st.write("•", n)
