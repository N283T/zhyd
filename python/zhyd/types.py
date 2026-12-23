"""Result and data types for the zhyd Python API."""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from typing import Any


@dataclass(frozen=True, slots=True)
class HydrogenStats:
    """Summary counts from hydrogen placement and optimization."""

    n_placed: int
    n_residues: int
    n_skipped_existing: int = 0
    n_skipped_inter_residue: int = 0
    n_skipped_missing_ref: int = 0
    n_skipped_quality_filter: int = 0
    n_distance_derived: int = 0
    n_movers: int = 0
    n_singletons: int = 0
    n_brute_force: int = 0
    n_vertex_cut: int = 0
    n_elimination: int = 0

    @property
    def total_skipped(self) -> int:
        return (
            self.n_skipped_existing
            + self.n_skipped_inter_residue
            + self.n_skipped_missing_ref
            + self.n_skipped_quality_filter
        )


@dataclass(frozen=True, slots=True)
class HydrogenResult:
    """In-memory result of ``add_hydrogens``."""

    text: str
    format: str
    stats: HydrogenStats
    state_report: dict[str, Any] | None = None
    log: dict[str, Any] | None = None


@dataclass(frozen=True, slots=True)
class BatchResult:
    """Summary of a directory batch run."""

    total_files: int
    successful: int
    failed: int
    threads: int
    total_time_ms: float


@dataclass(frozen=True, slots=True)
class PkaSiteId:
    """Residue and site identifier in a pKa report."""

    chain_label: str
    chain_auth: str
    comp_id: str
    seq_id: int
    auth_seq_id: int
    ins_code: str | None
    site: str


@dataclass(frozen=True, slots=True)
class PkaState:
    """Recommended protonation state at the reference pH."""

    macrostate: str
    tautomer: str | None
    formal_charge: int
    source: str
    applies_to_coordinates: bool


@dataclass(frozen=True, slots=True)
class PkaTerms:
    """Energy/shift decomposition of a predicted pKa."""

    model: float
    burial: float
    hydrogen_bond: float
    electrostatic: float
    coupling: float


@dataclass(frozen=True, slots=True)
class PkaDeterminant:
    """Per-partner contribution to a site's pKa shift."""

    partner_chain_auth: str
    partner_comp_id: str
    partner_auth_seq_id: int
    partner_ins_code: str | None
    partner_group: str
    term: str
    value: float


@dataclass(frozen=True, slots=True)
class PkaSite:
    """Predicted pKa and metadata for one titratable site."""

    id: PkaSiteId
    predicted: float
    terms: PkaTerms
    burial_fraction: float
    state: PkaState
    confidence: str
    warnings: tuple[str, ...] = ()
    determinants: tuple[PkaDeterminant, ...] = ()


@dataclass(frozen=True, slots=True)
class PkaExcludedSite:
    """Titratable residue deliberately excluded from pKa prediction."""

    id: PkaSiteId
    reason: str


@dataclass(frozen=True, slots=True)
class PkaModelResult:
    """pKa predictions for a single model in a structure."""

    model: int
    omitted_sites: int
    sites: tuple[PkaSite, ...]
    excluded_sites: tuple[PkaExcludedSite, ...] = ()


@dataclass(frozen=True, slots=True)
class PkaResult:
    """Structured result of ``predict_pka``."""

    schema_version: str
    report_kind: str
    status: str
    input: str
    parameter_version: str
    engine: str
    reference_ph: float
    warnings: tuple[str, ...]
    models: tuple[PkaModelResult, ...]
    raw_json: str = field(repr=False)

    @property
    def sites(self) -> tuple[PkaSite, ...]:
        """Convenience accessor returning all predicted sites across models."""
        if len(self.models) == 1:
            return self.models[0].sites
        return tuple(site for m in self.models for site in m.sites)

    @property
    def excluded_sites(self) -> tuple[PkaExcludedSite, ...]:
        """Convenience accessor returning all excluded sites across models."""
        if len(self.models) == 1:
            return self.models[0].excluded_sites
        return tuple(site for m in self.models for site in m.excluded_sites)

    def to_dict(self) -> dict[str, Any]:
        """Return the parsed JSON report dictionary."""
        return json.loads(self.raw_json)

    @classmethod
    def from_json(cls, raw_json: str) -> PkaResult:
        data = json.loads(raw_json)
        models: list[PkaModelResult] = []
        for m in data.get("models", ()):
            sites: list[PkaSite] = []
            for s in m.get("sites", ()):
                sid = s["id"]
                st = s["state"]
                pka_obj = s["pka"]
                terms_obj = pka_obj["terms"]
                dets = tuple(
                    PkaDeterminant(
                        partner_chain_auth=d["partner"]["chain_auth"],
                        partner_comp_id=d["partner"]["comp_id"],
                        partner_auth_seq_id=int(d["partner"]["auth_seq_id"]),
                        partner_ins_code=d["partner"].get("ins_code"),
                        partner_group=d["partner"]["group"],
                        term=d["term"],
                        value=float(d["value"]),
                    )
                    for d in pka_obj.get("determinants", ())
                )
                sites.append(
                    PkaSite(
                        id=PkaSiteId(
                            chain_label=sid["chain_label"],
                            chain_auth=sid["chain_auth"],
                            comp_id=sid["comp_id"],
                            seq_id=int(sid["seq_id"]),
                            auth_seq_id=int(sid["auth_seq_id"]),
                            ins_code=sid.get("ins_code"),
                            site=sid["site"],
                        ),
                        predicted=float(pka_obj["predicted"]),
                        terms=PkaTerms(
                            model=float(terms_obj["model"]),
                            burial=float(terms_obj["burial"]),
                            hydrogen_bond=float(terms_obj["hydrogen_bond"]),
                            electrostatic=float(terms_obj["electrostatic"]),
                            coupling=float(terms_obj["coupling"]),
                        ),
                        burial_fraction=float(pka_obj["burial_fraction"]),
                        state=PkaState(
                            macrostate=st["macrostate"],
                            tautomer=st.get("tautomer"),
                            formal_charge=int(st["formal_charge"]),
                            source=st["source"],
                            applies_to_coordinates=bool(st["applies_to_coordinates"]),
                        ),
                        confidence=s["confidence"],
                        warnings=tuple(s.get("warnings", ())),
                        determinants=dets,
                    )
                )
            excluded = tuple(
                PkaExcludedSite(
                    id=PkaSiteId(
                        chain_label=e["id"]["chain_label"],
                        chain_auth=e["id"]["chain_auth"],
                        comp_id=e["id"]["comp_id"],
                        seq_id=int(e["id"]["seq_id"]),
                        auth_seq_id=int(e["id"]["auth_seq_id"]),
                        ins_code=e["id"].get("ins_code"),
                        site=e["id"]["site"],
                    ),
                    reason=e["reason"],
                )
                for e in m.get("excluded_sites", ())
            )
            models.append(
                PkaModelResult(
                    model=int(m["model"]),
                    omitted_sites=int(m.get("omitted_sites", 0)),
                    sites=tuple(sites),
                    excluded_sites=excluded,
                )
            )
        return cls(
            schema_version=data["schema_version"],
            report_kind=data["report_kind"],
            status=data["status"],
            input=data["input"],
            parameter_version=data["parameter_version"],
            engine=data["engine"],
            reference_ph=float(data.get("reference_ph_for_recommended_state", 7.0)),
            warnings=tuple(data.get("warnings", ())),
            models=tuple(models),
            raw_json=raw_json,
        )
