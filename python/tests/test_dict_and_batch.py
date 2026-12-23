"""Tests for ComponentDict, compile_dict, and batch_add_hydrogens."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

import zhyd

MINI_CCD_CIF = """\
data_LIG
_chem_comp.id LIG
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
_chem_comp_atom.pdbx_aromatic_flag
_chem_comp_atom.pdbx_leaving_atom_flag
LIG C1 C 0 N N
LIG O1 O 0 N N
LIG H1 H 0 N N
LIG H2 H 0 N N
LIG H3 H 0 N N
LIG HO1 H 0 N N
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
LIG C1 O1 SING N
LIG C1 H1 SING N
LIG C1 H2 SING N
LIG C1 H3 SING N
LIG O1 HO1 SING N
"""


def test_compile_and_reuse_component_dict(tmp_path: Path, his_cif_path: Path) -> None:
    cif_dict = tmp_path / "mini.cif"
    zccd_dict = tmp_path / "mini.zccd"
    cif_dict.write_text(MINI_CCD_CIF, encoding="utf-8")

    n_compiled = zhyd.compile_dict(cif_dict, zccd_dict)
    assert n_compiled == 1
    assert zccd_dict.is_file()

    with zhyd.ComponentDict.from_file(zccd_dict) as ccd:
        assert len(ccd) == 1
        assert "components=1" in repr(ccd)
        res = zhyd.add_hydrogens(his_cif_path, ccd_dict=ccd)
        assert res.stats.n_placed > 0

    assert "closed" in repr(ccd)
    with pytest.raises(ValueError, match="closed"):
        _ = len(ccd)


def test_batch_add_hydrogens(tmp_path: Path, his_cif_path: Path, af_small_cif_path: Path) -> None:
    in_dir = tmp_path / "in"
    out_dir = tmp_path / "out"
    jsonl_path = tmp_path / "batch.jsonl"
    in_dir.mkdir()
    shutil.copy2(his_cif_path, in_dir / "his.cif")
    shutil.copy2(af_small_cif_path, in_dir / "af.cif")

    res = zhyd.batch_add_hydrogens(
        in_dir,
        out_dir,
        n_threads=2,
        jsonl_path=jsonl_path,
        gzip_output=True,
    )
    assert res.total_files == 2
    assert res.successful == 2
    assert res.failed == 0
    assert res.total_time_ms >= 0.0
    assert (out_dir / "his.cif.gz").is_file()
    assert (out_dir / "af.cif.gz").is_file()
    assert jsonl_path.is_file()
    assert len(jsonl_path.read_text(encoding="utf-8").strip().splitlines()) == 2


def test_batch_empty_dir_raises(tmp_path: Path) -> None:
    empty_dir = tmp_path / "empty"
    empty_dir.mkdir()
    with pytest.raises(FileNotFoundError):
        zhyd.batch_add_hydrogens(empty_dir, tmp_path / "out")
