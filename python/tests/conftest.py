"""Shared pytest fixtures for zhyd Python tests."""

from __future__ import annotations

from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
TEST_DATA_DIR = REPO_ROOT / "src" / "test_data"
EXAMPLES_DATA_DIR = REPO_ROOT / "examples" / "data"


@pytest.fixture(scope="session")
def his_cif_path() -> Path:
    return TEST_DATA_DIR / "his.cif"


@pytest.fixture(scope="session")
def af_small_cif_path() -> Path:
    return EXAMPLES_DATA_DIR / "AF-P0A9J6-F1-model_v6.cif"


@pytest.fixture(scope="session")
def gz_cif_path() -> Path:
    return EXAMPLES_DATA_DIR / "6fys.cif.gz"


@pytest.fixture(scope="session")
def minimal_pdb_text() -> str:
    return (
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 10.00           N\n"
        "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 10.00           C\n"
        "ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 10.00           C\n"
        "ATOM      4  O   ALA A   1       1.246   2.390   0.000  1.00 10.00           O\n"
        "ATOM      5  CB  ALA A   1       1.986  -0.760  -1.217  1.00 10.00           C\n"
        "ATOM      6  OXT ALA A   1       3.250   1.550   0.000  1.00 10.00           O\n"
        "END\n"
    )
