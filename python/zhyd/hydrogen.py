"""Hydrogen placement, optimization, and batch processing API."""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Literal

from zhyd._ffi import (
    ZHYD_BOND_MODE_NEUTRON,
    ZHYD_BOND_MODE_XRAY,
    ZHYD_EMPIRICAL_MODE_PARITY,
    ZHYD_EMPIRICAL_MODE_ZHYD,
    ZHYD_FORMAT_AUTO,
    ZHYD_FORMAT_MMCIF,
    ZHYD_FORMAT_PDB,
    ZHYD_ISOTOPE_DEUTERIUM,
    ZHYD_ISOTOPE_HYDROGEN,
    ZHYD_NTERM_AGGRESSIVE,
    ZHYD_NTERM_AUTO,
    ZHYD_NTERM_NEUTRAL,
    ZHYD_OK,
    _get_lib,
    _raise_for_code,
    _take_utf8_buffer,
)
from zhyd.dictionary import ComponentDict
from zhyd.types import BatchResult, HydrogenResult, HydrogenStats

FormatName = Literal["auto", "mmcif", "cif", "pdb", "ent"]
BondMode = Literal["neutron", "xray"]
IsotopeName = Literal["hydrogen", "h", "deuterium", "d"]
NtermMode = Literal["auto", "aggressive", "neutral"]
PhMode = Literal["zhyd", "parity"]

_PDB_RECORD_PREFIXES = (
    b"HEADER",
    b"TITLE ",
    b"COMPND",
    b"REMARK",
    b"CRYST1",
    b"MODEL ",
    b"ATOM  ",
    b"HETATM",
    b"SSBOND",
    b"LINK  ",
    b"SEQRES",
)


def _format_code(fmt: str | None) -> int:
    if fmt is None or fmt == "auto":
        return ZHYD_FORMAT_AUTO
    lower = fmt.lower()
    if lower in ("mmcif", "cif"):
        return ZHYD_FORMAT_MMCIF
    if lower in ("pdb", "ent"):
        return ZHYD_FORMAT_PDB
    msg = f"Unsupported format {fmt!r}; expected 'mmcif', 'pdb', or 'auto'"
    raise ValueError(msg)


def _sniff_format_from_bytes(data: bytes) -> tuple[int, str]:
    """Infer mmCIF vs PDB from raw in-memory content."""
    if len(data) >= 2 and data[0] == 0x1F and data[1] == 0x8B:
        # Gzipped bytes without filename: default to mmCIF unless format specified.
        return ZHYD_FORMAT_MMCIF, "mmcif"
    head = data[:4096]
    if b"_atom_site." in head or head.lstrip().startswith(b"data_"):
        return ZHYD_FORMAT_MMCIF, "mmcif"
    for line in head.splitlines()[:32]:
        if line.startswith(_PDB_RECORD_PREFIXES):
            return ZHYD_FORMAT_PDB, "pdb"
    return ZHYD_FORMAT_MMCIF, "mmcif"


def _detect_format_from_path(path: Path) -> str:
    name = path.name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    if name.endswith((".pdb", ".ent")):
        return "pdb"
    return "mmcif"


def _bond_mode_code(mode: str) -> int:
    lower = mode.lower()
    if lower == "neutron":
        return ZHYD_BOND_MODE_NEUTRON
    if lower == "xray":
        return ZHYD_BOND_MODE_XRAY
    msg = f"Unsupported bond_mode {mode!r}; expected 'neutron' or 'xray'"
    raise ValueError(msg)


def _isotope_code(isotope: str) -> int:
    lower = isotope.lower()
    if lower in ("hydrogen", "h"):
        return ZHYD_ISOTOPE_HYDROGEN
    if lower in ("deuterium", "d"):
        return ZHYD_ISOTOPE_DEUTERIUM
    msg = f"Unsupported isotope {isotope!r}; expected 'hydrogen' or 'deuterium'"
    raise ValueError(msg)


def _nterm_mode_code(mode: str) -> int:
    lower = mode.lower()
    if lower == "auto":
        return ZHYD_NTERM_AUTO
    if lower == "aggressive":
        return ZHYD_NTERM_AGGRESSIVE
    if lower == "neutral":
        return ZHYD_NTERM_NEUTRAL
    msg = f"Unsupported nterm_mode {mode!r}; expected 'auto', 'aggressive', or 'neutral'"
    raise ValueError(msg)


def _ph_mode_code(mode: str) -> int:
    lower = mode.lower()
    if lower == "zhyd":
        return ZHYD_EMPIRICAL_MODE_ZHYD
    if lower == "parity":
        return ZHYD_EMPIRICAL_MODE_PARITY
    msg = f"Unsupported ph_mode {mode!r}; expected 'zhyd' or 'parity'"
    raise ValueError(msg)


def _model_code(model: int | Literal["all", "first"] | None) -> int:
    if model is None or model == "all":
        return 0
    if model == "first":
        return -1
    if isinstance(model, bool) or not isinstance(model, int) or model < 1:
        msg = f"model must be None, 'all', 'first', or a positive integer, got {model!r}"
        raise ValueError(msg)
    return model


def _build_run_options(
    ffi: Any,
    *,
    format_code: int,
    no_opt: bool,
    no_flip: bool,
    strip_h: bool,
    validate: bool,
    quiet: bool,
    water: bool,
    water_phantom: bool,
    water_max_b: float | None,
    water_min_occ: float | None,
    water_metal_cutoff: float | None,
    bond_mode: str,
    isotope: str,
    nterm_mode: str,
    ph: float | None,
    ph_mode: str,
    model: int | Literal["all", "first"] | None,
    n_threads: int,
    ccd_dict: ComponentDict | None,
    sdf_dict: ComponentDict | None,
    protonation_path: str | os.PathLike[str] | None,
    fix_path: str | os.PathLike[str] | None,
    json_path: str | os.PathLike[str] | None = None,
    state_json_path: str | os.PathLike[str] | None = None,
    want_state_json: bool = False,
    want_log_json: bool = False,
) -> tuple[Any, list[Any]]:
    """Construct a C ``ZhydRunOptions*`` and keepalive references."""
    if n_threads < 0:
        msg = f"n_threads must be non-negative, got {n_threads}"
        raise ValueError(msg)

    keepalive: list[Any] = []
    opts = ffi.new("ZhydRunOptions*")
    opts.format = format_code
    opts.no_opt = int(bool(no_opt))
    opts.no_flip = int(bool(no_flip))
    opts.strip_h = int(bool(strip_h))
    opts.validate = int(bool(validate))
    opts.quiet = int(bool(quiet))
    opts.water_enabled = int(bool(water))
    opts.water_phantom = int(bool(water_phantom))
    if water_max_b is not None:
        opts.water_has_max_b = 1
        opts.water_max_b = float(water_max_b)
    if water_min_occ is not None:
        opts.water_has_min_occ = 1
        opts.water_min_occ = float(water_min_occ)
    if water_metal_cutoff is not None:
        opts.water_has_metal_cutoff = 1
        opts.water_metal_cutoff = float(water_metal_cutoff)
    opts.bond_mode = _bond_mode_code(bond_mode)
    opts.isotope = _isotope_code(isotope)
    opts.nterm_mode = _nterm_mode_code(nterm_mode)
    if ph is not None:
        opts.has_ph = 1
        opts.ph = float(ph)
    opts.ph_mode = _ph_mode_code(ph_mode)
    opts.model_num = _model_code(model)
    opts.opt_threads = int(n_threads)

    if ccd_dict is not None:
        opts.dict = ccd_dict._require_open()
    if sdf_dict is not None:
        opts.sdf_dict = sdf_dict._require_open()

    def _cstr(path: str | os.PathLike[str] | None) -> Any:
        if path is None:
            return ffi.NULL
        buf = ffi.new("char[]", os.fsencode(path))
        keepalive.append(buf)
        return buf

    opts.protonation_path = _cstr(protonation_path)
    opts.fix_path = _cstr(fix_path)
    opts.json_path = _cstr(json_path)
    opts.state_json_path = _cstr(state_json_path)
    opts.want_state_json = int(bool(want_state_json))
    opts.want_log_json = int(bool(want_log_json))

    return opts, keepalive


def _stats_from_c(c_stats: Any) -> HydrogenStats:
    return HydrogenStats(
        n_placed=int(c_stats.n_placed),
        n_residues=int(c_stats.n_residues),
        n_skipped_existing=int(c_stats.n_skipped_existing),
        n_skipped_inter_residue=int(c_stats.n_skipped_inter_residue),
        n_skipped_missing_ref=int(c_stats.n_skipped_missing_ref),
        n_skipped_quality_filter=int(c_stats.n_skipped_quality_filter),
        n_distance_derived=int(c_stats.n_distance_derived),
        n_movers=int(c_stats.n_movers),
        n_singletons=int(c_stats.n_singletons),
        n_brute_force=int(c_stats.n_brute_force),
        n_vertex_cut=int(c_stats.n_vertex_cut),
        n_elimination=int(c_stats.n_elimination),
    )


def _resolve_source_bytes(
    source: str | bytes | bytearray | memoryview | os.PathLike[str],
    fmt: str | None,
) -> tuple[bytes, bytes, int, str]:
    """Return ``(raw_bytes, input_name_bytes, format_code, format_label)``."""
    if isinstance(source, (bytes, bytearray, memoryview)):
        raw = bytes(source)
        code = _format_code(fmt)
        if code == ZHYD_FORMAT_AUTO:
            code, label = _sniff_format_from_bytes(raw)
        else:
            label = "pdb" if code == ZHYD_FORMAT_PDB else "mmcif"
        name = b"<memory>.pdb" if label == "pdb" else b"<memory>.cif"
        return raw, name, code, label

    if isinstance(source, str) and ("\n" in source or "\r" in source):
        raw = source.encode("utf-8")
        code = _format_code(fmt)
        if code == ZHYD_FORMAT_AUTO:
            code, label = _sniff_format_from_bytes(raw)
        else:
            label = "pdb" if code == ZHYD_FORMAT_PDB else "mmcif"
        name = b"<memory>.pdb" if label == "pdb" else b"<memory>.cif"
        return raw, name, code, label

    path = Path(source)
    raw = path.read_bytes()
    code = _format_code(fmt)
    if code == ZHYD_FORMAT_AUTO:
        label = _detect_format_from_path(path)
        code = ZHYD_FORMAT_PDB if label == "pdb" else ZHYD_FORMAT_MMCIF
    else:
        label = "pdb" if code == ZHYD_FORMAT_PDB else "mmcif"
    return raw, os.fsencode(path), code, label


def add_hydrogens(
    source: str | bytes | bytearray | memoryview | os.PathLike[str],
    *,
    format: FormatName | None = None,
    ph: float | None = None,
    ph_mode: PhMode = "zhyd",
    no_opt: bool = False,
    no_flip: bool = False,
    strip_h: bool = False,
    water: bool = False,
    water_phantom: bool = False,
    water_max_b: float | None = None,
    water_min_occ: float | None = None,
    water_metal_cutoff: float | None = None,
    bond_mode: BondMode = "neutron",
    isotope: IsotopeName = "hydrogen",
    nterm_mode: NtermMode = "auto",
    model: int | Literal["all", "first"] | None = None,
    n_threads: int = 0,
    ccd_dict: ComponentDict | None = None,
    sdf_dict: ComponentDict | None = None,
    protonation_path: str | os.PathLike[str] | None = None,
    fix_path: str | os.PathLike[str] | None = None,
    include_state_report: bool = False,
    include_log: bool = False,
    validate: bool = False,
    quiet: bool = True,
) -> HydrogenResult:
    """Place and optimize hydrogens on a structure, returning the result in memory.

    Args:
        source: Path to an mmCIF/PDB file (plain or ``.gz``), or raw structure
            content as ``str`` (containing newlines) or ``bytes`` (plain or gzipped).
        format: Input/output structure format (``"mmcif"``, ``"pdb"``, or ``None``/``"auto"``).
        ph: Optional target pH for pKa-driven protonation states.
        ph_mode: Empirical pKa mode used with ``ph`` (``"zhyd"`` or ``"parity"``).
        no_opt: Skip H-orientation optimization (geometric placement only).
        no_flip: Disable ASN/GLN/HIS ring/amide flips during optimization.
        strip_h: Remove existing hydrogens before placement.
        water: Place hydrogens on water molecules (HOH/WAT).
        water_phantom: Place zero-occupancy phantom hydrogens on isolated waters.
        water_max_b: Max B-factor for water placement (default 40.0).
        water_min_occ: Min occupancy for water placement (default 0.66).
        water_metal_cutoff: Metal coordination cutoff in Å for water skipping (default 3.2).
        bond_mode: ``"neutron"`` (default) or ``"xray"`` bond lengths.
        isotope: ``"hydrogen"`` (default) or ``"deuterium"`` for added atoms.
        nterm_mode: N-terminal protonation policy (``"auto"``, ``"aggressive"``, ``"neutral"``).
        model: ``None``/``"all"``, ``"first"``, or a 1-based model number.
        n_threads: Optimizer worker threads (``0`` = auto).
        ccd_dict: Pre-loaded :class:`ComponentDict` for CCD ligand topology.
        sdf_dict: Pre-loaded :class:`ComponentDict` from an SDF file.
        protonation_path: Optional protonation override file path.
        fix_path: Optional mover fix-override file path.
        include_state_report: Include parsed protonation state JSON report in result.
        include_log: Include parsed mover optimization log JSON in result.
        validate: Run post-placement validation diagnostics (prints if ``quiet=False``).
        quiet: Suppress diagnostic stderr output (default ``True``).

    Returns:
        :class:`HydrogenResult` containing the protonated structure text and stats.
    """
    raw, input_name, fmt_code, fmt_label = _resolve_source_bytes(source, format)
    ffi, lib = _get_lib()
    opts, _keepalive = _build_run_options(
        ffi,
        format_code=fmt_code,
        no_opt=no_opt,
        no_flip=no_flip,
        strip_h=strip_h,
        validate=validate,
        quiet=quiet,
        water=water,
        water_phantom=water_phantom,
        water_max_b=water_max_b,
        water_min_occ=water_min_occ,
        water_metal_cutoff=water_metal_cutoff,
        bond_mode=bond_mode,
        isotope=isotope,
        nterm_mode=nterm_mode,
        ph=ph,
        ph_mode=ph_mode,
        model=model,
        n_threads=n_threads,
        ccd_dict=ccd_dict,
        sdf_dict=sdf_dict,
        protonation_path=protonation_path,
        fix_path=fix_path,
        want_state_json=include_state_report,
        want_log_json=include_log,
    )

    out_ptr = ffi.new("uint8_t**")
    out_len = ffi.new("size_t*")
    state_ptr = ffi.new("uint8_t**") if include_state_report else ffi.NULL
    state_len = ffi.new("size_t*") if include_state_report else ffi.NULL
    log_ptr = ffi.new("uint8_t**") if include_log else ffi.NULL
    log_len = ffi.new("size_t*") if include_log else ffi.NULL
    stats_c = ffi.new("ZhydProcessStats*")

    in_buf = ffi.from_buffer("const uint8_t[]", raw)
    code = lib.zhyd_add_hydrogens_buffer(
        in_buf,
        len(raw),
        input_name,
        opts,
        out_ptr,
        out_len,
        state_ptr,
        state_len,
        log_ptr,
        log_len,
        stats_c,
    )
    if code != ZHYD_OK:
        _raise_for_code(code, ffi, lib, "add_hydrogens failed")

    text = _take_utf8_buffer(ffi, lib, out_ptr, out_len)
    state_report: dict[str, Any] | None = None
    if include_state_report:
        state_str = _take_utf8_buffer(ffi, lib, state_ptr, state_len)
        if state_str:
            state_report = json.loads(state_str)
    log_data: dict[str, Any] | None = None
    if include_log:
        log_str = _take_utf8_buffer(ffi, lib, log_ptr, log_len)
        if log_str:
            log_data = json.loads(log_str)

    return HydrogenResult(
        text=text,
        format=fmt_label,
        stats=_stats_from_c(stats_c),
        state_report=state_report,
        log=log_data,
    )


def add_hydrogens_file(
    input_path: str | os.PathLike[str],
    output_path: str | os.PathLike[str],
    *,
    format: FormatName | None = None,
    ph: float | None = None,
    ph_mode: PhMode = "zhyd",
    no_opt: bool = False,
    no_flip: bool = False,
    strip_h: bool = False,
    water: bool = False,
    water_phantom: bool = False,
    water_max_b: float | None = None,
    water_min_occ: float | None = None,
    water_metal_cutoff: float | None = None,
    bond_mode: BondMode = "neutron",
    isotope: IsotopeName = "hydrogen",
    nterm_mode: NtermMode = "auto",
    model: int | Literal["all", "first"] | None = None,
    n_threads: int = 0,
    ccd_dict: ComponentDict | None = None,
    sdf_dict: ComponentDict | None = None,
    protonation_path: str | os.PathLike[str] | None = None,
    fix_path: str | os.PathLike[str] | None = None,
    json_path: str | os.PathLike[str] | None = None,
    state_json_path: str | os.PathLike[str] | None = None,
    validate: bool = False,
    quiet: bool = True,
) -> HydrogenStats:
    """Process a structure file directly to an output file (supports ``.gz`` input & output)."""
    ffi, lib = _get_lib()
    opts, _keepalive = _build_run_options(
        ffi,
        format_code=_format_code(format),
        no_opt=no_opt,
        no_flip=no_flip,
        strip_h=strip_h,
        validate=validate,
        quiet=quiet,
        water=water,
        water_phantom=water_phantom,
        water_max_b=water_max_b,
        water_min_occ=water_min_occ,
        water_metal_cutoff=water_metal_cutoff,
        bond_mode=bond_mode,
        isotope=isotope,
        nterm_mode=nterm_mode,
        ph=ph,
        ph_mode=ph_mode,
        model=model,
        n_threads=n_threads,
        ccd_dict=ccd_dict,
        sdf_dict=sdf_dict,
        protonation_path=protonation_path,
        fix_path=fix_path,
        json_path=json_path,
        state_json_path=state_json_path,
    )
    stats_c = ffi.new("ZhydProcessStats*")
    code = lib.zhyd_add_hydrogens_file(
        os.fsencode(Path(input_path)),
        os.fsencode(Path(output_path)),
        opts,
        stats_c,
    )
    if code != ZHYD_OK:
        _raise_for_code(code, ffi, lib, f"add_hydrogens_file failed for '{input_path}'")
    return _stats_from_c(stats_c)


def batch_add_hydrogens(
    input_dir: str | os.PathLike[str],
    output_dir: str | os.PathLike[str] | None = None,
    *,
    n_threads: int = 0,
    gzip_output: bool = False,
    jsonl_path: str | os.PathLike[str] | None = None,
    ccd_dict: ComponentDict | None = None,
    dict_path: str | os.PathLike[str] | None = None,
    sdf_dict: ComponentDict | None = None,
    sdf_path: str | os.PathLike[str] | None = None,
    ph: float | None = None,
    ph_mode: PhMode = "zhyd",
    no_opt: bool = False,
    no_flip: bool = False,
    strip_h: bool = False,
    water: bool = False,
    water_phantom: bool = False,
    water_max_b: float | None = None,
    water_min_occ: float | None = None,
    water_metal_cutoff: float | None = None,
    bond_mode: BondMode = "neutron",
    isotope: IsotopeName = "hydrogen",
    nterm_mode: NtermMode = "auto",
    model: int | Literal["all", "first"] | None = None,
    protonation_path: str | os.PathLike[str] | None = None,
    fix_path: str | os.PathLike[str] | None = None,
    quiet: bool = True,
    raise_on_failure: bool = True,
) -> BatchResult:
    """Process all structure files in ``input_dir`` in parallel using Zig worker threads."""
    if n_threads < 0:
        msg = f"n_threads must be non-negative, got {n_threads}"
        raise ValueError(msg)

    ffi, lib = _get_lib()
    opts, _keepalive = _build_run_options(
        ffi,
        format_code=ZHYD_FORMAT_AUTO,
        no_opt=no_opt,
        no_flip=no_flip,
        strip_h=strip_h,
        validate=False,
        quiet=quiet,
        water=water,
        water_phantom=water_phantom,
        water_max_b=water_max_b,
        water_min_occ=water_min_occ,
        water_metal_cutoff=water_metal_cutoff,
        bond_mode=bond_mode,
        isotope=isotope,
        nterm_mode=nterm_mode,
        ph=ph,
        ph_mode=ph_mode,
        model=model,
        n_threads=1,
        ccd_dict=ccd_dict,
        sdf_dict=sdf_dict,
        protonation_path=protonation_path,
        fix_path=fix_path,
    )

    stats_c = ffi.new("ZhydBatchStats*")
    out_dir_arg = os.fsencode(Path(output_dir)) if output_dir is not None else ffi.NULL
    jsonl_arg = os.fsencode(Path(jsonl_path)) if jsonl_path is not None else ffi.NULL
    dict_path_arg = os.fsencode(Path(dict_path)) if dict_path is not None else ffi.NULL
    sdf_path_arg = os.fsencode(Path(sdf_path)) if sdf_path is not None else ffi.NULL

    code = lib.zhyd_batch_dir(
        os.fsencode(Path(input_dir)),
        out_dir_arg,
        opts,
        int(n_threads),
        int(bool(gzip_output)),
        jsonl_arg,
        dict_path_arg,
        sdf_path_arg,
        stats_c,
    )
    result = BatchResult(
        total_files=int(stats_c.total_files),
        successful=int(stats_c.successful),
        failed=int(stats_c.failed),
        threads=int(stats_c.threads),
        total_time_ms=float(stats_c.total_time_ns) / 1_000_000.0,
    )
    if code != ZHYD_OK:
        if not raise_on_failure and result.total_files > 0 and result.failed > 0:
            return result
        _raise_for_code(code, ffi, lib, f"batch_add_hydrogens failed for '{input_dir}'")
    return result
