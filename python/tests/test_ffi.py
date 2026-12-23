"""Tests for FFI loading, ABI checking, and metadata exports."""

from __future__ import annotations

from pathlib import Path

import pytest

import zhyd
from zhyd._ffi import _EXPECTED_ABI_VERSION, _check_abi_version, _find_library, _get_lib


def test_version_and_abi() -> None:
    assert zhyd.get_version() == zhyd.__version__
    _, lib = _get_lib()
    assert lib.zhyd_abi_version() == _EXPECTED_ABI_VERSION
    assert isinstance(zhyd.has_propka(), bool)


def test_find_library_exists() -> None:
    lib_path = _find_library()
    assert lib_path.is_file()


def test_abi_version_mismatch_raises_import_error() -> None:
    class FakeLib:
        def zhyd_abi_version(self) -> int:
            return _EXPECTED_ABI_VERSION + 99

    with pytest.raises(ImportError, match="ABI version"):
        _check_abi_version(FakeLib(), Path("/fake/libzhyd.so"))


def test_missing_abi_symbol_raises_import_error() -> None:
    class OldLib:
        pass

    with pytest.raises(ImportError, match="does not export zhyd_abi_version"):
        _check_abi_version(OldLib(), Path("/fake/libzhyd.so"))
