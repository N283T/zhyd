"""Tests for pKa prediction Python API."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import zhyd


def test_predict_pka_file_and_memory_match(af_small_cif_path: Path, tmp_path: Path) -> None:
    out_json = tmp_path / "pka.json"
    res_file = zhyd.predict_pka(af_small_cif_path, determinants=True, output_path=out_json)

    assert out_json.is_file()
    assert out_json.read_text(encoding="utf-8") == res_file.raw_json
    assert res_file.schema_version == "zhyd.protonation.v1"
    assert len(res_file.models) == 1
    assert len(res_file.sites) > 20
    assert any(len(s.determinants) > 0 for s in res_file.sites)

    # Compare against in-memory bytes
    res_mem = zhyd.predict_pka(af_small_cif_path.read_bytes(), format="mmcif", determinants=True)
    assert len(res_mem.sites) == len(res_file.sites)
    for sf, sm in zip(res_file.sites, res_mem.sites, strict=True):
        assert sf.id == sm.id
        assert sf.predicted == pytest.approx(sm.predicted, abs=1e-4)

    parsed = res_file.to_dict()
    assert parsed == json.loads(res_file.raw_json)


def test_predict_pka_engines_and_pdb(his_cif_path: Path, minimal_pdb_text: str) -> None:
    res_builtin = zhyd.predict_pka(his_cif_path, engine="builtin", model_only=True)
    assert len(res_builtin.sites) == 3
    for s in res_builtin.sites:
        assert s.terms.burial == 0.0
        assert s.terms.hydrogen_bond == 0.0
        assert s.terms.electrostatic == 0.0

    res_parity = zhyd.predict_pka(his_cif_path, engine="empirical", empirical_mode="parity")
    assert len(res_parity.sites) >= 1

    res_pdb = zhyd.predict_pka(minimal_pdb_text, engine="builtin")
    assert len(res_pdb.sites) >= 2


def test_predict_pka_validation_errors(his_cif_path: Path) -> None:
    with pytest.raises(ValueError, match="Unsupported pKa engine"):
        zhyd.predict_pka(his_cif_path, engine="nope")  # type: ignore[arg-type]

    with pytest.raises(ValueError, match="model_only"):
        zhyd.predict_pka(his_cif_path, engine="empirical", model_only=True)

    with pytest.raises(ValueError, match="determinants"):
        zhyd.predict_pka(his_cif_path, engine="builtin", determinants=True)

    if not zhyd.has_propka():
        with pytest.raises(NotImplementedError, match="PROPKA"):
            zhyd.predict_pka(his_cif_path, engine="propka")
