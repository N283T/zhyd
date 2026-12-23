"""Tests for hydrogen placement and optimization Python API."""

from __future__ import annotations

import gzip
import threading
from pathlib import Path

import pytest

import zhyd


def test_add_hydrogens_from_path_mmcif(his_cif_path: Path) -> None:
    res = zhyd.add_hydrogens(his_cif_path, include_state_report=True, include_log=True)
    assert res.format == "mmcif"
    assert res.stats.n_residues == 1
    assert res.stats.n_placed > 0
    assert "_atom_site." in res.text
    assert res.state_report is not None
    assert res.state_report["report_kind"] == "applied_protonation_state"
    assert res.log is not None
    assert 0 < res.log["hydrogens_added"] <= res.stats.n_placed


def test_add_hydrogens_from_in_memory_cif_and_gzip_bytes(his_cif_path: Path) -> None:
    cif_text = his_cif_path.read_text(encoding="utf-8")
    res_str = zhyd.add_hydrogens(cif_text)
    assert res_str.format == "mmcif"
    assert res_str.stats.n_placed > 0

    gz_bytes = gzip.compress(cif_text.encode("utf-8"))
    res_gz = zhyd.add_hydrogens(gz_bytes, format="mmcif")
    assert res_gz.stats.n_placed == res_str.stats.n_placed
    assert res_gz.text == res_str.text


def test_add_hydrogens_pdb_auto_sniff_and_options(minimal_pdb_text: str) -> None:
    res = zhyd.add_hydrogens(minimal_pdb_text)
    assert res.format == "pdb"
    assert res.stats.n_residues == 1
    assert res.stats.n_placed > 0
    assert "ATOM  " in res.text

    # Re-running with strip_h=True reproduces the same H count
    res2 = zhyd.add_hydrogens(res.text, strip_h=True, bond_mode="xray", isotope="deuterium")
    assert res2.stats.n_placed == res.stats.n_placed
    assert " D" in res2.text


def test_add_hydrogens_ph_and_real_protein(af_small_cif_path: Path) -> None:
    res_default = zhyd.add_hydrogens(af_small_cif_path)
    res_low_ph = zhyd.add_hydrogens(af_small_cif_path, ph=3.0, include_state_report=True)
    res_high_ph = zhyd.add_hydrogens(af_small_cif_path, ph=11.0, include_state_report=True)

    assert res_default.stats.n_residues == 309
    assert res_low_ph.stats.n_placed > res_high_ph.stats.n_placed
    assert res_low_ph.state_report is not None
    assert res_low_ph.state_report["parameter_version"] is not None


def test_add_hydrogens_file_roundtrip_and_gz(gz_cif_path: Path, tmp_path: Path) -> None:
    out_cif = tmp_path / "out.cif"
    out_gz = tmp_path / "out.cif.gz"

    stats1 = zhyd.add_hydrogens_file(gz_cif_path, out_cif, n_threads=2)
    stats2 = zhyd.add_hydrogens_file(gz_cif_path, out_gz, n_threads=2)

    assert stats1.n_placed > 0
    assert stats1.n_placed == stats2.n_placed
    assert out_cif.is_file()
    assert out_gz.is_file()
    assert gzip.decompress(out_gz.read_bytes()) == out_cif.read_bytes()


def test_add_hydrogens_error_handling(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        zhyd.add_hydrogens(tmp_path / "nonexistent.cif")

    with pytest.raises(FileNotFoundError):
        zhyd.add_hydrogens(str(tmp_path / "nonexistent.cif"))

    with pytest.raises(ValueError, match="Unsupported format"):
        zhyd.add_hydrogens("data_x\n", format="xyz")  # type: ignore[arg-type]

    with pytest.raises(ValueError, match="non-empty"):
        zhyd.add_hydrogens(b"")


def test_add_hydrogens_multithreaded_python_calls(his_cif_path: Path) -> None:
    cif_text = his_cif_path.read_text(encoding="utf-8")
    errors: list[BaseException] = []
    counts: list[int] = []

    def worker() -> None:
        try:
            for _ in range(5):
                r = zhyd.add_hydrogens(cif_text, n_threads=1)
                counts.append(r.stats.n_placed)
        except BaseException as e:
            errors.append(e)

    threads = [threading.Thread(target=worker) for _ in range(4)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert not errors
    assert len(counts) == 20
    assert len(set(counts)) == 1
