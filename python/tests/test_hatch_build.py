"""Tests for hatch_build.py ZHYD_NO_BUNDLE handling and root detection."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest


def _load_hatch_build():
    path = Path(__file__).resolve().parent.parent / "hatch_build.py"
    spec = importlib.util.spec_from_file_location("zhyd_hatch_build", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_find_zig_root_in_checkout() -> None:
    mod = _load_hatch_build()
    hook = mod.ZigBuildHook.__new__(mod.ZigBuildHook)
    python_dir = Path(__file__).resolve().parent.parent
    assert hook._find_zig_root(python_dir) == python_dir.parent


def test_no_bundle_rejects_stale_native_files(tmp_path: Path) -> None:
    mod = _load_hatch_build()
    hook = mod.ZigBuildHook.__new__(mod.ZigBuildHook)
    pkg = tmp_path / "zhyd"
    pkg.mkdir()
    (pkg / "libzhyd.so").write_bytes(b"fake")
    with pytest.raises(RuntimeError, match="ZHYD_NO_BUNDLE=1"):
        hook._check_nothing_to_bundle(pkg)
