"""Fail-closed TopoLock stage-08 integration contracts."""

from .contracts import (
    ADMISSION_SCHEMA,
    CLOSURE_GATE_SCHEMA,
    EVENT_TIMING_SCHEMA,
    FEATURE_SCHEMA,
    MODEL_SCHEMA,
    PASSAGE_EVENT_SCHEMA,
    PROVENANCE_SCHEMA,
    TOPOLOGY_SCHEMA,
    validate_feature_record,
    validate_passage_event,
)
from .errors import ContractError, DomainError, GateError, ProvenanceError

__all__ = [
    "ContractError",
    "ADMISSION_SCHEMA",
    "CLOSURE_GATE_SCHEMA",
    "EVENT_TIMING_SCHEMA",
    "DomainError",
    "FEATURE_SCHEMA",
    "GateError",
    "MODEL_SCHEMA",
    "PASSAGE_EVENT_SCHEMA",
    "PROVENANCE_SCHEMA",
    "ProvenanceError",
    "TOPOLOGY_SCHEMA",
    "validate_feature_record",
    "validate_passage_event",
]
