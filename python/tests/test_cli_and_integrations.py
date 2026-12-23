"""Tests for CLI wrapper, build hook, and optional library integrations."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from zhyd.cli import _find_binary


def test_cli_binary_invocation() -> None:
    binary = _find_binary()
    proc = subprocess.run([binary, "--version"], capture_output=True, text=True, check=True)
    combined = proc.stdout + proc.stderr
    assert "zhyd" in combined and "0." in combined


def test_python_m_zhyd_help() -> None:
    proc = subprocess.run(
        [sys.executable, "-m", "zhyd", "--help"],
        capture_output=True,
        text=True,
        check=True,
    )
    assert "zhyd" in (proc.stdout + proc.stderr).lower()


def test_gemmi_integration_if_installed(af_small_cif_path: Path) -> None:
    gemmi = pytest.importorskip("gemmi")
    from zhyd.integrations.gemmi import add_hydrogens, add_hydrogens_with_result, predict_pka

    st = gemmi.read_structure(str(af_small_cif_path))
    st_h, res = add_hydrogens_with_result(st, include_log=True)
    assert res.stats.n_placed > 0
    assert res.log is not None
    n_h = sum(1 for ch in st_h[0] for r in ch for a in r if a.is_hydrogen())
    assert n_h == res.log["hydrogens_added"]

    st_h2 = add_hydrogens(st)
    assert sum(1 for ch in st_h2[0] for r in ch for a in r if a.is_hydrogen()) == n_h

    pka = predict_pka(st)
    assert len(pka.sites) > 20


def test_biotite_integration_if_installed(af_small_cif_path: Path) -> None:
    strucio = pytest.importorskip("biotite.structure.io")
    from zhyd.integrations.biotite import add_hydrogens_with_result, predict_pka

    atoms = strucio.load_structure(str(af_small_cif_path))
    atoms_h, res = add_hydrogens_with_result(atoms, include_log=True)
    assert res.stats.n_placed > 0
    assert res.log is not None
    assert int((atoms_h.element == "H").sum()) == res.log["hydrogens_added"]

    pka = predict_pka(atoms)
    assert len(pka.sites) > 20


def test_biopython_integration_if_installed(af_small_cif_path: Path) -> None:
    mmcif_parser = pytest.importorskip("Bio.PDB.MMCIFParser")
    from zhyd.integrations.biopython import add_hydrogens_with_result, predict_pka

    st = mmcif_parser.MMCIFParser(QUIET=True).get_structure("prot", str(af_small_cif_path))
    st_h, res = add_hydrogens_with_result(st, include_log=True)
    assert res.stats.n_placed > 0
    assert res.log is not None
    n_h = sum(1 for a in st_h.get_atoms() if a.element == "H")
    assert n_h == res.log["hydrogens_added"]

    pka = predict_pka(st)
    assert len(pka.sites) > 20
