"""FFI bindings and shared library loading for zhyd."""

from __future__ import annotations

import filecmp
import os
import sys
from pathlib import Path
from typing import Any, NoReturn

from cffi import FFI

# Error codes from src/c_api.zig
ZHYD_OK = 0
ZHYD_ERROR_INVALID_INPUT = -1
ZHYD_ERROR_OUT_OF_MEMORY = -2
ZHYD_ERROR_FILE_IO = -3
ZHYD_ERROR_PARSE = -4
ZHYD_ERROR_PROCESSING = -5
ZHYD_ERROR_NO_FILES = -6
ZHYD_ERROR_SOME_FAILED = -7
ZHYD_ERROR_UNSUPPORTED = -8

# Enum constants from src/c_api.zig
ZHYD_FORMAT_AUTO = 0
ZHYD_FORMAT_MMCIF = 1
ZHYD_FORMAT_PDB = 2

ZHYD_BOND_MODE_NEUTRON = 0
ZHYD_BOND_MODE_XRAY = 1

ZHYD_ISOTOPE_HYDROGEN = 0
ZHYD_ISOTOPE_DEUTERIUM = 1

ZHYD_NTERM_AUTO = 0
ZHYD_NTERM_AGGRESSIVE = 1
ZHYD_NTERM_NEUTRAL = 2

ZHYD_PKA_ENGINE_DEFAULT = 0
ZHYD_PKA_ENGINE_EMPIRICAL = 1
ZHYD_PKA_ENGINE_BUILTIN = 2
ZHYD_PKA_ENGINE_PROPKA = 3

ZHYD_EMPIRICAL_MODE_ZHYD = 0
ZHYD_EMPIRICAL_MODE_PARITY = 1

# Must match ABI_VERSION in src/c_api.zig
_EXPECTED_ABI_VERSION = 1

_CDEF = """
    typedef struct ZhydDict ZhydDict;

    typedef struct {
        int format;
        uint8_t no_opt;
        uint8_t no_flip;
        uint8_t strip_h;
        uint8_t validate;
        uint8_t quiet;
        uint8_t water_enabled;
        uint8_t water_phantom;
        uint8_t water_has_max_b;
        uint8_t water_has_min_occ;
        uint8_t water_has_metal_cutoff;
        float water_max_b;
        float water_min_occ;
        float water_metal_cutoff;
        int bond_mode;
        int isotope;
        int nterm_mode;
        uint8_t has_ph;
        float ph;
        int ph_mode;
        int32_t model_num;
        uint32_t opt_threads;
        const ZhydDict* dict;
        const ZhydDict* sdf_dict;
        const char* protonation_path;
        const char* fix_path;
        const char* json_path;
        const char* state_json_path;
        uint8_t want_state_json;
        uint8_t want_log_json;
    } ZhydRunOptions;

    typedef struct {
        uint32_t n_placed;
        uint32_t n_residues;
        uint32_t n_skipped_existing;
        uint32_t n_skipped_inter_residue;
        uint32_t n_skipped_missing_ref;
        uint32_t n_skipped_quality_filter;
        uint32_t n_distance_derived;
        uint32_t n_movers;
        uint32_t n_singletons;
        uint32_t n_brute_force;
        uint32_t n_vertex_cut;
        uint32_t n_elimination;
    } ZhydProcessStats;

    typedef struct {
        uint32_t total_files;
        uint32_t successful;
        uint32_t failed;
        uint32_t threads;
        uint64_t total_time_ns;
    } ZhydBatchStats;

    typedef struct {
        int engine;
        int empirical_mode;
        int format;
        int32_t model_num;
        int nterm_mode;
        uint8_t determinants;
        uint8_t model_only;
        uint8_t propka_keep_waters;
        const char* parameters_path;
    } ZhydPkaOptions;

    // Metadata & memory
    const char* zhyd_version(void);
    int zhyd_abi_version(void);
    uint8_t zhyd_has_propka(void);
    const char* zhyd_last_error(void);
    void zhyd_free_buffer(uint8_t* ptr, size_t len);

    // Dictionary handles
    int zhyd_dict_load_file(const char* path, ZhydDict** out_dict);
    int zhyd_dict_load_sdf_file(const char* path, ZhydDict** out_dict);
    size_t zhyd_dict_count(const ZhydDict* dict);
    void zhyd_dict_destroy(ZhydDict* dict);
    int zhyd_compile_dict(
        const char* input_path, const char* output_path, size_t* out_n_components
    );

    // Hydrogen placement & optimization
    int zhyd_add_hydrogens_buffer(
        const uint8_t* input_ptr, size_t input_len, const char* input_name,
        const ZhydRunOptions* options,
        uint8_t** out_ptr, size_t* out_len,
        uint8_t** state_json_ptr, size_t* state_json_len,
        uint8_t** log_json_ptr, size_t* log_json_len,
        ZhydProcessStats* out_stats
    );

    int zhyd_add_hydrogens_file(
        const char* input_path, const char* output_path,
        const ZhydRunOptions* options,
        ZhydProcessStats* out_stats
    );

    int zhyd_batch_dir(
        const char* input_dir, const char* output_dir,
        const ZhydRunOptions* options,
        uint32_t n_threads, uint8_t gzip_output,
        const char* jsonl_path, const char* dict_path, const char* sdf_path,
        ZhydBatchStats* out_stats
    );

    // pKa prediction
    int zhyd_predict_pka_buffer(
        const uint8_t* input_ptr, size_t input_len, const char* input_name,
        const ZhydPkaOptions* options,
        uint8_t** out_json_ptr, size_t* out_json_len,
        uint32_t* out_n_sites
    );

    int zhyd_predict_pka_file(
        const char* input_path, const char* output_path,
        const ZhydPkaOptions* options,
        uint8_t** out_json_ptr, size_t* out_json_len,
        uint32_t* out_n_sites
    );
"""


def _library_file_name() -> str:
    if sys.platform == "darwin":
        return "libzhyd.dylib"
    if sys.platform == "win32":
        return "zhyd.dll"
    return "libzhyd.so"


def _environment_directories(kind: str) -> list[Path]:
    """Return directories under sys.prefix / sys.base_prefix for 'lib' or 'bin'."""
    prefixes: list[Path] = []
    for raw in (sys.prefix, sys.base_prefix):
        p = Path(raw)
        if p not in prefixes:
            prefixes.append(p)
    dirs: list[Path] = []
    for prefix in prefixes:
        if sys.platform == "win32":
            dirs.append(prefix / "Library" / "bin")
        else:
            dirs.append(prefix / kind)
    return dirs


def _choose_checkout_library(bundled: Path, built: Path) -> Path:
    """When both a bundled copy and zig-out build exist in a checkout, prefer the newer one."""
    try:
        if filecmp.cmp(bundled, built, shallow=False):
            return bundled
    except OSError:
        pass
    return built if built.stat().st_mtime >= bundled.stat().st_mtime else bundled


def _find_library() -> Path:
    """Locate the zhyd shared library."""
    if lib_path := os.environ.get("ZHYD_LIB"):
        return Path(lib_path)

    lib_name = _library_file_name()
    package_dir = Path(__file__).parent
    checkout_root = package_dir.parent.parent

    bundled = package_dir / lib_name
    built = next(
        (
            path
            for path in (
                checkout_root / "zig-out" / "lib" / lib_name,
                checkout_root / "zig-out" / "bin" / lib_name,
            )
            if path.exists()
        ),
        None,
    )

    if bundled.exists() and built is not None:
        return _choose_checkout_library(bundled, built)
    if bundled.exists():
        return bundled
    if built is not None:
        return built

    searched = [
        *_environment_directories("lib"),
        Path("/usr/local/lib"),
        Path("/usr/lib"),
    ]
    for directory in searched:
        path = directory / lib_name
        if path.exists():
            return path

    msg = (
        f"Could not find {lib_name}: it is not bundled in the zhyd package "
        f"({package_dir}) and not in {', '.join(str(d) for d in searched)}. "
        "Build it with 'zig build -Doptimize=ReleaseFast', install a zhyd wheel, "
        "or set ZHYD_LIB to the shared library path."
    )
    raise FileNotFoundError(msg)


def _check_abi_version(lib: Any, lib_path: Path) -> None:
    rebuild = (
        "Rebuild it with 'zig build -Doptimize=ReleaseFast' from the same checkout as this "
        "package, reinstall zhyd, or point ZHYD_LIB at a matching library."
    )
    try:
        found = lib.zhyd_abi_version()
    except AttributeError as e:
        msg = (
            f"The zhyd library {lib_path} does not export zhyd_abi_version() "
            f"(expected ABI version {_EXPECTED_ABI_VERSION}). {rebuild}"
        )
        raise ImportError(msg) from e
    if found != _EXPECTED_ABI_VERSION:
        msg = (
            f"The zhyd library {lib_path} has ABI version {found}, but this Python package "
            f"expects ABI version {_EXPECTED_ABI_VERSION}. {rebuild}"
        )
        raise ImportError(msg)


def _load_library() -> tuple[FFI, Any]:
    ffi = FFI()
    ffi.cdef(_CDEF)
    lib_path = _find_library()
    lib = ffi.dlopen(str(lib_path))
    _check_abi_version(lib, lib_path)
    return ffi, lib


_ffi: FFI | None = None
_lib: Any = None


def _get_lib() -> tuple[FFI, Any]:
    global _ffi, _lib
    if _ffi is None:
        _ffi, _lib = _load_library()
    return _ffi, _lib


def get_version() -> str:
    """Return the version string of the underlying Zig zhyd library."""
    ffi, lib = _get_lib()
    return ffi.string(lib.zhyd_version()).decode("utf-8")


def has_propka() -> bool:
    """Return whether the loaded zhyd library was compiled with PROPKA support."""
    _, lib = _get_lib()
    return bool(lib.zhyd_has_propka())


def _last_error(ffi: FFI, lib: Any) -> str:
    raw = lib.zhyd_last_error()
    if raw == ffi.NULL:
        return ""
    return ffi.string(raw).decode("utf-8", errors="replace")


def _raise_for_code(code: int, ffi: FFI, lib: Any, context: str = "zhyd call failed") -> NoReturn:
    detail = _last_error(ffi, lib)
    msg = f"{context}: {detail}" if detail else f"{context} (error code {code})"
    if code == ZHYD_ERROR_INVALID_INPUT:
        raise ValueError(msg)
    if code == ZHYD_ERROR_OUT_OF_MEMORY:
        raise MemoryError(msg)
    if code == ZHYD_ERROR_FILE_IO:
        if "FileNotFound" in detail:
            raise FileNotFoundError(msg)
        if "AccessDenied" in detail:
            raise PermissionError(msg)
        if "IsDir" in detail:
            raise IsADirectoryError(msg)
        if "NotDir" in detail:
            raise NotADirectoryError(msg)
        raise OSError(msg)
    if code == ZHYD_ERROR_PARSE:
        raise ValueError(msg)
    if code == ZHYD_ERROR_NO_FILES:
        raise FileNotFoundError(msg)
    if code == ZHYD_ERROR_UNSUPPORTED:
        raise NotImplementedError(msg)
    raise RuntimeError(msg)


def _take_utf8_buffer(ffi: FFI, lib: Any, ptr_box: Any, len_box: Any) -> str:
    """Copy a C-allocated UTF-8 buffer to a Python str and free it."""
    ptr = ptr_box[0]
    length = int(len_box[0])
    if ptr == ffi.NULL or length == 0:
        return ""
    try:
        return bytes(ffi.buffer(ptr, length)).decode("utf-8")
    finally:
        lib.zhyd_free_buffer(ptr, length)
