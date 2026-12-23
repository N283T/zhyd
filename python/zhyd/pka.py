"""Protein pKa prediction API."""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Literal

from zhyd._ffi import (
    ZHYD_EMPIRICAL_MODE_PARITY,
    ZHYD_EMPIRICAL_MODE_ZHYD,
    ZHYD_OK,
    ZHYD_PKA_ENGINE_BUILTIN,
    ZHYD_PKA_ENGINE_DEFAULT,
    ZHYD_PKA_ENGINE_EMPIRICAL,
    ZHYD_PKA_ENGINE_PROPKA,
    _get_lib,
    _raise_for_code,
    _take_utf8_buffer,
)
from zhyd.hydrogen import (
    FormatName,
    NtermMode,
    PhMode,
    _format_code,
    _model_code,
    _nterm_mode_code,
    _resolve_source_bytes,
)
from zhyd.types import PkaResult

PkaEngineName = Literal["default", "empirical", "builtin", "propka"]


def _engine_code(engine: str) -> int:
    lower = engine.lower()
    if lower == "default":
        return ZHYD_PKA_ENGINE_DEFAULT
    if lower == "empirical":
        return ZHYD_PKA_ENGINE_EMPIRICAL
    if lower == "builtin":
        return ZHYD_PKA_ENGINE_BUILTIN
    if lower == "propka":
        return ZHYD_PKA_ENGINE_PROPKA
    msg = (
        f"Unsupported pKa engine {engine!r}; "
        "expected 'default', 'empirical', 'builtin', or 'propka'"
    )
    raise ValueError(msg)


def _empirical_mode_code(mode: str) -> int:
    lower = mode.lower()
    if lower == "zhyd":
        return ZHYD_EMPIRICAL_MODE_ZHYD
    if lower == "parity":
        return ZHYD_EMPIRICAL_MODE_PARITY
    msg = f"Unsupported empirical_mode {mode!r}; expected 'zhyd' or 'parity'"
    raise ValueError(msg)


def _build_pka_options(
    ffi: Any,
    *,
    engine: str,
    empirical_mode: str,
    format_code: int,
    model: int | Literal["all", "first"] | None,
    nterm_mode: str,
    determinants: bool,
    model_only: bool,
    propka_keep_waters: bool,
    parameters_path: str | os.PathLike[str] | None,
) -> tuple[Any, list[Any]]:
    keepalive: list[Any] = []
    opts = ffi.new("ZhydPkaOptions*")
    opts.engine = _engine_code(engine)
    opts.empirical_mode = _empirical_mode_code(empirical_mode)
    opts.format = format_code
    opts.model_num = _model_code(model)
    opts.nterm_mode = _nterm_mode_code(nterm_mode)
    opts.determinants = int(bool(determinants))
    opts.model_only = int(bool(model_only))
    opts.propka_keep_waters = int(bool(propka_keep_waters))
    if parameters_path is not None:
        buf = ffi.new("char[]", os.fsencode(Path(parameters_path)))
        keepalive.append(buf)
        opts.parameters_path = buf
    else:
        opts.parameters_path = ffi.NULL
    return opts, keepalive


def predict_pka(
    source: str | bytes | bytearray | memoryview | os.PathLike[str],
    *,
    format: FormatName | None = None,
    engine: PkaEngineName = "default",
    empirical_mode: PhMode = "zhyd",
    model: int | Literal["all", "first"] | None = None,
    nterm_mode: NtermMode = "auto",
    determinants: bool = False,
    model_only: bool = False,
    propka_keep_waters: bool = False,
    parameters_path: str | os.PathLike[str] | None = None,
    output_path: str | os.PathLike[str] | None = None,
) -> PkaResult:
    """Predict pKa values for titratable protein sites.

    Args:
        source: Path to an mmCIF/PDB file (plain or ``.gz``), or raw structure
            content as ``str`` (containing newlines) or ``bytes`` (plain or gzipped).
        format: Input structure format (``"mmcif"``, ``"pdb"``, or ``None``/``"auto"``).
        engine: pKa engine (``"default"``, ``"empirical"``, ``"builtin"``, or ``"propka"``).
        empirical_mode: ``"zhyd"`` (default) or ``"parity"`` for the empirical engine.
        model: ``None``/``"all"``, ``"first"``, or a 1-based model number.
        nterm_mode: N-terminal policy (``"auto"``, ``"aggressive"``, ``"neutral"``).
        determinants: Include per-partner determinant breakdowns (empirical engine).
        model_only: Report model pKa values without structure shifts (builtin engine).
        propka_keep_waters: Keep water molecules in PROPKA engine.
        parameters_path: Optional custom JSON parameter file path.
        output_path: Optional path to also write the JSON report to disk.

    Returns:
        :class:`PkaResult` with parsed site predictions and ``raw_json``.
    """
    ffi, lib = _get_lib()
    out_json_ptr = ffi.new("uint8_t**")
    out_json_len = ffi.new("size_t*")
    out_n_sites = ffi.new("uint32_t*")

    is_in_memory = isinstance(source, (bytes, bytearray, memoryview)) or (
        isinstance(source, str) and ("\n" in source or "\r" in source)
    )

    if not is_in_memory:
        path = Path(source)
        opts, _keepalive = _build_pka_options(
            ffi,
            engine=engine,
            empirical_mode=empirical_mode,
            format_code=_format_code(format),
            model=model,
            nterm_mode=nterm_mode,
            determinants=determinants,
            model_only=model_only,
            propka_keep_waters=propka_keep_waters,
            parameters_path=parameters_path,
        )
        out_path_arg = os.fsencode(Path(output_path)) if output_path is not None else ffi.NULL
        code = lib.zhyd_predict_pka_file(
            os.fsencode(path),
            out_path_arg,
            opts,
            out_json_ptr,
            out_json_len,
            out_n_sites,
        )
        if code != ZHYD_OK:
            _raise_for_code(code, ffi, lib, f"predict_pka failed for '{path}'")
        raw_json = _take_utf8_buffer(ffi, lib, out_json_ptr, out_json_len)
        return PkaResult.from_json(raw_json)

    raw, input_name, fmt_code, _fmt_label = _resolve_source_bytes(source, format)
    opts, _keepalive = _build_pka_options(
        ffi,
        engine=engine,
        empirical_mode=empirical_mode,
        format_code=fmt_code,
        model=model,
        nterm_mode=nterm_mode,
        determinants=determinants,
        model_only=model_only,
        propka_keep_waters=propka_keep_waters,
        parameters_path=parameters_path,
    )
    in_buf = ffi.from_buffer("const uint8_t[]", raw)
    code = lib.zhyd_predict_pka_buffer(
        in_buf,
        len(raw),
        input_name,
        opts,
        out_json_ptr,
        out_json_len,
        out_n_sites,
    )
    if code != ZHYD_OK:
        _raise_for_code(code, ffi, lib, "predict_pka failed")
    raw_json = _take_utf8_buffer(ffi, lib, out_json_ptr, out_json_len)
    if output_path is not None:
        Path(output_path).write_text(raw_json, encoding="utf-8")
    return PkaResult.from_json(raw_json)
