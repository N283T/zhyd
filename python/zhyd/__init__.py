"""zhyd: Fast hydrogen placement, H-orientation optimization, and pKa prediction."""

from __future__ import annotations

from zhyd._ffi import get_version, has_propka
from zhyd.dictionary import ComponentDict, compile_dict
from zhyd.hydrogen import add_hydrogens, add_hydrogens_file, batch_add_hydrogens
from zhyd.pka import predict_pka
from zhyd.types import (
    BatchResult,
    HydrogenResult,
    HydrogenStats,
    PkaDeterminant,
    PkaExcludedSite,
    PkaModelResult,
    PkaResult,
    PkaSite,
    PkaSiteId,
    PkaState,
    PkaTerms,
)

__version__ = "0.6.0"

__all__ = [
    "__version__",
    "get_version",
    "has_propka",
    "ComponentDict",
    "compile_dict",
    "add_hydrogens",
    "add_hydrogens_file",
    "batch_add_hydrogens",
    "predict_pka",
    "HydrogenStats",
    "HydrogenResult",
    "BatchResult",
    "PkaSiteId",
    "PkaState",
    "PkaTerms",
    "PkaDeterminant",
    "PkaSite",
    "PkaExcludedSite",
    "PkaModelResult",
    "PkaResult",
]
