"""Biopython integration for zhyd.

Requires: ``pip install zhyd[biopython]``

Example::

    from Bio.PDB import MMCIFParser
    from zhyd.integrations.biopython import add_hydrogens, predict_pka

    structure = MMCIFParser(QUIET=True).get_structure("prot", "protein.cif")
    structure_h = add_hydrogens(structure, ph=7.4)
    pka = predict_pka(structure)
"""

from __future__ import annotations

import io
from typing import TYPE_CHECKING, Any

from zhyd.hydrogen import add_hydrogens as _add_hydrogens
from zhyd.pka import predict_pka as _predict_pka
from zhyd.types import HydrogenResult, PkaResult

if TYPE_CHECKING:
    from Bio.PDB.Structure import Structure

__all__ = [
    "add_hydrogens",
    "add_hydrogens_with_result",
    "predict_pka",
]


def _import_biopython() -> tuple[Any, Any]:
    try:
        from Bio.PDB.mmcifio import MMCIFIO
        from Bio.PDB.MMCIFParser import MMCIFParser

        return MMCIFIO, MMCIFParser
    except ImportError as e:
        msg = (
            "biopython is required for this integration. "
            "Install with: pip install zhyd[biopython]"
        )
        raise ImportError(msg) from e


def _structure_to_mmcif(structure: Structure, mmcif_io_cls: Any) -> str:
    writer = mmcif_io_cls()
    writer.set_structure(structure)
    buf = io.StringIO()
    writer.save(buf)
    return buf.getvalue()


def add_hydrogens_with_result(
    structure: Structure,
    *,
    structure_id: str | None = None,
    **kwargs: Any,
) -> tuple[Structure, HydrogenResult]:
    """Add and optimize hydrogens on a Biopython ``Structure``.

    Returns ``(structure, HydrogenResult)``.
    """
    mmcif_io_cls, parser_cls = _import_biopython()
    cif_text = _structure_to_mmcif(structure, mmcif_io_cls)
    result = _add_hydrogens(cif_text, format="mmcif", **kwargs)
    parser = parser_cls(QUIET=True)
    new_structure = parser.get_structure(structure_id or structure.id, io.StringIO(result.text))
    return new_structure, result


def add_hydrogens(
    structure: Structure,
    *,
    structure_id: str | None = None,
    **kwargs: Any,
) -> Structure:
    """Add and optimize hydrogens on a Biopython ``Structure`` and return a new structure."""
    new_structure, _ = add_hydrogens_with_result(structure, structure_id=structure_id, **kwargs)
    return new_structure


def predict_pka(structure: Structure, **kwargs: Any) -> PkaResult:
    """Predict pKa values for titratable sites in a Biopython ``Structure``."""
    mmcif_io_cls, _ = _import_biopython()
    cif_text = _structure_to_mmcif(structure, mmcif_io_cls)
    return _predict_pka(cif_text, format="mmcif", **kwargs)
