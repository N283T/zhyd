"""Reusable CCD / SDF component dictionary handles."""

from __future__ import annotations

import contextlib
import os
from pathlib import Path
from types import TracebackType
from typing import Any

from zhyd._ffi import ZHYD_OK, _get_lib, _raise_for_code


class ComponentDict:
    """Loaded CCD (``.zccd`` / ``.cif`` / ``.cif.gz``) or SDF topology dictionary.

    Loading a dictionary once and passing it to multiple :func:`zhyd.add_hydrogens`
    or :func:`zhyd.batch_add_hydrogens` calls avoids repeated parsing overhead.
    """

    def __init__(self, _handle: Any) -> None:
        self._handle = _handle

    @classmethod
    def from_file(cls, path: str | os.PathLike[str]) -> ComponentDict:
        """Load a CCD dictionary from a ``.zccd``, ``.cif``, or ``.cif.gz`` file."""
        ffi, lib = _get_lib()
        out = ffi.new("ZhydDict**")
        code = lib.zhyd_dict_load_file(os.fsencode(path), out)
        if code != ZHYD_OK:
            _raise_for_code(code, ffi, lib, f"Failed to load dictionary '{path}'")
        return cls(out[0])

    @classmethod
    def from_sdf(cls, path: str | os.PathLike[str]) -> ComponentDict:
        """Load ligand bond topology from an SDF file."""
        ffi, lib = _get_lib()
        out = ffi.new("ZhydDict**")
        code = lib.zhyd_dict_load_sdf_file(os.fsencode(path), out)
        if code != ZHYD_OK:
            _raise_for_code(code, ffi, lib, f"Failed to load SDF dictionary '{path}'")
        return cls(out[0])

    def _require_open(self) -> Any:
        if self._handle is None:
            msg = "ComponentDict has been closed"
            raise ValueError(msg)
        return self._handle

    def __len__(self) -> int:
        handle = self._require_open()
        _, lib = _get_lib()
        return int(lib.zhyd_dict_count(handle))

    def close(self) -> None:
        """Release the underlying native dictionary memory."""
        if self._handle is not None:
            _, lib = _get_lib()
            lib.zhyd_dict_destroy(self._handle)
            self._handle = None

    def __enter__(self) -> ComponentDict:
        self._require_open()
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_val: BaseException | None,
        exc_tb: TracebackType | None,
    ) -> None:
        self.close()

    def __del__(self) -> None:
        if getattr(self, "_handle", None) is not None:
            with contextlib.suppress(Exception):
                self.close()

    def __repr__(self) -> str:
        if self._handle is None:
            return "ComponentDict(<closed>)"
        return f"ComponentDict(components={len(self)})"


def compile_dict(
    input_path: str | os.PathLike[str],
    output_path: str | os.PathLike[str],
) -> int:
    """Compile a text CCD mmCIF (or ``.cif.gz``) file into a fast binary ``.zccd`` file.

    Returns the number of compiled components.
    """
    ffi, lib = _get_lib()
    n_comp = ffi.new("size_t*")
    code = lib.zhyd_compile_dict(
        os.fsencode(Path(input_path)),
        os.fsencode(Path(output_path)),
        n_comp,
    )
    if code != ZHYD_OK:
        _raise_for_code(code, ffi, lib, f"Failed to compile dictionary '{input_path}'")
    return int(n_comp[0])
