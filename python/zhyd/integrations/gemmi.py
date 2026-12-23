"""Gemmi integration for zhyd.

Requires: ``pip install zhyd[gemmi]``

Example::

    import gemmi
    from zhyd.integrations.gemmi import add_hydrogens, predict_pka

    st = gemmi.read_structure("protein.cif")
    st_h = add_hydrogens(st, ph=7.4)
    pka = predict_pka(st)
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from zhyd.hydrogen import add_hydrogens as _add_hydrogens
from zhyd.pka import predict_pka as _predict_pka
from zhyd.types import HydrogenResult, PkaResult

if TYPE_CHECKING:
    import gemmi

__all__ = [
    "add_hydrogens",
    "add_hydrogens_with_result",
    "predict_pka",
]


def _import_gemmi() -> Any:
    try:
        import gemmi

        return gemmi
    except ImportError as e:
        msg = "gemmi is required for this integration. Install with: pip install zhyd[gemmi]"
        raise ImportError(msg) from e


def add_hydrogens_with_result(
    structure: gemmi.Structure,
    **kwargs: Any,
) -> tuple[gemmi.Structure, HydrogenResult]:
    """Add and optimize hydrogens on a ``gemmi.Structure``.

    Returns ``(structure, HydrogenResult)``.
    """
    gemmi_mod = _import_gemmi()
    cif_text = structure.make_mmcif_document().as_string()
    result = _add_hydrogens(cif_text, format="mmcif", **kwargs)
    doc = gemmi_mod.cif.read_string(result.text)
    new_structure = gemmi_mod.make_structure_from_block(doc.sole_block())
    return new_structure, result


def add_hydrogens(structure: gemmi.Structure, **kwargs: Any) -> gemmi.Structure:
    """Add and optimize hydrogens on a ``gemmi.Structure`` and return a new structure."""
    new_structure, _ = add_hydrogens_with_result(structure, **kwargs)
    return new_structure


def predict_pka(structure: gemmi.Structure, **kwargs: Any) -> PkaResult:
    """Predict pKa values for titratable sites in a ``gemmi.Structure``."""
    _import_gemmi()
    cif_text = structure.make_mmcif_document().as_string()
    return _predict_pka(cif_text, format="mmcif", **kwargs)
