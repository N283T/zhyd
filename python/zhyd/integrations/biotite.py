"""Biotite integration for zhyd.

Requires: ``pip install zhyd[biotite]``

Example::

    import biotite.structure.io as strucio
    from zhyd.integrations.biotite import add_hydrogens, predict_pka

    atoms = strucio.load_structure("protein.cif")
    atoms_h = add_hydrogens(atoms, ph=7.4)
    pka = predict_pka(atoms)
"""

from __future__ import annotations

import io
from typing import TYPE_CHECKING, Any

from zhyd.hydrogen import add_hydrogens as _add_hydrogens
from zhyd.pka import predict_pka as _predict_pka
from zhyd.types import HydrogenResult, PkaResult

if TYPE_CHECKING:
    from biotite.structure import AtomArray, AtomArrayStack

__all__ = [
    "add_hydrogens",
    "add_hydrogens_with_result",
    "predict_pka",
]


def _import_biotite() -> tuple[Any, Any]:
    try:
        import biotite.structure as struc
        import biotite.structure.io.pdbx as pdbx

        return struc, pdbx
    except ImportError as e:
        msg = "biotite is required for this integration. Install with: pip install zhyd[biotite]"
        raise ImportError(msg) from e


def _atoms_to_mmcif(atoms: AtomArray | AtomArrayStack, pdbx: Any) -> str:
    cif_file = pdbx.CIFFile()
    pdbx.set_structure(cif_file, atoms)
    buf = io.StringIO()
    cif_file.write(buf)
    return buf.getvalue()


def add_hydrogens_with_result(
    atoms: AtomArray | AtomArrayStack,
    **kwargs: Any,
) -> tuple[AtomArray | AtomArrayStack, HydrogenResult]:
    """Add and optimize hydrogens on a Biotite ``AtomArray`` or ``AtomArrayStack``."""
    struc, pdbx = _import_biotite()
    is_stack = isinstance(atoms, struc.AtomArrayStack)
    cif_text = _atoms_to_mmcif(atoms, pdbx)
    result = _add_hydrogens(cif_text, format="mmcif", **kwargs)
    out_cif = pdbx.CIFFile.read(io.StringIO(result.text))
    new_atoms = pdbx.get_structure(out_cif) if is_stack else pdbx.get_structure(out_cif, model=1)
    return new_atoms, result


def add_hydrogens(
    atoms: AtomArray | AtomArrayStack,
    **kwargs: Any,
) -> AtomArray | AtomArrayStack:
    """Add and optimize hydrogens on a Biotite ``AtomArray`` or ``AtomArrayStack``."""
    new_atoms, _ = add_hydrogens_with_result(atoms, **kwargs)
    return new_atoms


def predict_pka(atoms: AtomArray | AtomArrayStack, **kwargs: Any) -> PkaResult:
    """Predict pKa values for titratable sites in a Biotite ``AtomArray`` or ``AtomArrayStack``."""
    _, pdbx = _import_biotite()
    cif_text = _atoms_to_mmcif(atoms, pdbx)
    return _predict_pka(cif_text, format="mmcif", **kwargs)
