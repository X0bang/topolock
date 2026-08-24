"""Typed failures used to keep integration paths fail closed."""


class ContractError(ValueError):
    """A versioned artifact violates its structural or semantic contract."""


class ProvenanceError(ContractError):
    """Required lineage, digest, seed, or source information is absent/invalid."""


class AlignmentError(ContractError):
    """Streams cannot be joined without overlap, gap, or timing ambiguity."""


class DomainError(ContractError):
    """A model input is outside its declared calibration domain."""


class GateError(ContractError):
    """A scientific gate required for a requested claim has not passed."""
