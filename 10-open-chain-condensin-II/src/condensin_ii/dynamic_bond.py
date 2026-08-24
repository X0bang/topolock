"""Fixed-index OpenMM bond updater for a dynamic condensin slip-link.

OpenMM can update per-bond parameter values in an existing ``Context``, but it
cannot change the particles belonging to an existing bond.  This module makes
that API constraint explicit: all candidate particle pairs are registered
before Context construction, and a motor update only toggles their per-bond
``k`` values.

Lengths are in nanometres and force constants in kJ mol-1 nm-2, matching
OpenMM's native unit system.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
import hashlib
import json
from types import MappingProxyType
from typing import Any

import openmm


BondPair = tuple[int, int]
_ENERGY_EXPRESSION = "0.5*k*(r-r0)^2"


def _validate_pair(pair: object) -> BondPair:
    if not isinstance(pair, (tuple, list)) or len(pair) != 2:
        raise ValueError("each candidate bond must be a two-item pair")
    left, right = pair
    if (
        not isinstance(left, int)
        or isinstance(left, bool)
        or not isinstance(right, int)
        or isinstance(right, bool)
    ):
        raise ValueError("candidate bond particle indices must be integers")
    if left < 0 or right < 0:
        raise ValueError("candidate bond particle indices must be non-negative")
    if left >= right:
        raise ValueError("candidate bonds must use canonical left < right ordering")
    return left, right


def canonical_candidate_pairs(candidate_pairs: Iterable[BondPair]) -> tuple[BondPair, ...]:
    """Validate and canonically order a non-empty set of unique candidates."""

    pairs = tuple(_validate_pair(pair) for pair in candidate_pairs)
    if not pairs:
        raise ValueError("at least one candidate bond is required")
    if len(set(pairs)) != len(pairs):
        raise ValueError("candidate bonds must be unique")
    return tuple(sorted(pairs))


def _validate_parameters(r0_nm: float, force_group: int) -> tuple[float, int]:
    if isinstance(r0_nm, bool) or not isinstance(r0_nm, (int, float)) or r0_nm <= 0:
        raise ValueError("r0_nm must be a positive finite number")
    r0 = float(r0_nm)
    if r0 == float("inf") or r0 != r0:
        raise ValueError("r0_nm must be a positive finite number")
    if (
        not isinstance(force_group, int)
        or isinstance(force_group, bool)
        or not 0 <= force_group <= 31
    ):
        raise ValueError("force_group must be an integer in [0, 31]")
    return r0, force_group


def make_inactive_candidate_force(
    candidate_pairs: Iterable[BondPair],
    *,
    r0_nm: float,
    force_group: int = 31,
) -> openmm.CustomBondForce:
    """Build a candidate force with every per-bond ``k`` set to zero.

    This helper exists for the Phase-0 null-equivalence check.  A standalone
    ``CustomBondForce`` does not create nonbonded exclusions.  Production
    activation should be managed by :class:`FixedIndexBondRegistry`.
    """

    pairs = canonical_candidate_pairs(candidate_pairs)
    r0, group = _validate_parameters(r0_nm, force_group)
    force = openmm.CustomBondForce(_ENERGY_EXPRESSION)
    force.addPerBondParameter("k")
    force.addPerBondParameter("r0")
    force.setForceGroup(group)
    force.setName("condensin_fixed_index_candidates")
    for left, right in pairs:
        force.addBond(left, right, (0.0, r0))
    return force


class FixedIndexBondRegistry:
    """Own a preallocated candidate force with a bound/unbound state.

    ``initial_active_pair`` is activated before Context creation.  Subsequent
    calls to :meth:`set_active_pair` modify only the old and new per-bond
    parameter records, then perform exactly one parameter upload.  A bound
    registry has exactly one active pair; :meth:`disable` represents motor
    unbinding with zero active pairs.  Idempotent requests perform no upload.
    """

    def __init__(
        self,
        candidate_pairs: Iterable[BondPair],
        *,
        initial_active_pair: BondPair,
        k_active_kj_mol_nm2: float,
        r0_nm: float,
        force_group: int = 31,
    ) -> None:
        pairs = canonical_candidate_pairs(candidate_pairs)
        initial_pair = _validate_pair(initial_active_pair)
        if initial_pair not in pairs:
            raise ValueError("initial_active_pair is not in the candidate registry")
        if (
            isinstance(k_active_kj_mol_nm2, bool)
            or not isinstance(k_active_kj_mol_nm2, (int, float))
            or k_active_kj_mol_nm2 <= 0
        ):
            raise ValueError("k_active_kj_mol_nm2 must be a positive finite number")
        k_active = float(k_active_kj_mol_nm2)
        if k_active == float("inf") or k_active != k_active:
            raise ValueError("k_active_kj_mol_nm2 must be a positive finite number")
        r0, group = _validate_parameters(r0_nm, force_group)

        self._candidate_pairs = pairs
        self._pair_to_bond_index = {pair: index for index, pair in enumerate(pairs)}
        self._fixed_endpoints = pairs
        self._k_active = k_active
        self._r0_nm = r0
        self._active_pair = initial_pair
        self._upload_count = 0
        self._force = make_inactive_candidate_force(pairs, r0_nm=r0, force_group=group)
        initial_index = self._pair_to_bond_index[initial_pair]
        left, right = initial_pair
        self._force.setBondParameters(initial_index, left, right, (k_active, r0))
        self.assert_invariants()

    @property
    def force(self) -> openmm.CustomBondForce:
        """The force to add to an OpenMM System before constructing Context."""

        return self._force

    @property
    def candidate_pairs(self) -> tuple[BondPair, ...]:
        return self._candidate_pairs

    @property
    def pair_to_bond_index(self) -> Mapping[BondPair, int]:
        return MappingProxyType(self._pair_to_bond_index)

    @property
    def active_pair(self) -> BondPair | None:
        return self._active_pair

    @property
    def k_active_kj_mol_nm2(self) -> float:
        return self._k_active

    @property
    def r0_nm(self) -> float:
        return self._r0_nm

    @property
    def force_group(self) -> int:
        return self._force.getForceGroup()

    @property
    def upload_count(self) -> int:
        return self._upload_count

    @property
    def registry_sha256(self) -> str:
        payload: dict[str, Any] = {
            "candidate_pairs": self._candidate_pairs,
            "energy_expression": _ENERGY_EXPRESSION,
            "force_group": self.force_group,
            "k_active_kj_mol_nm2": self._k_active,
            "r0_nm": self._r0_nm,
        }
        canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"))
        return hashlib.sha256(canonical.encode("utf-8")).hexdigest()

    def bond_parameters(self, pair: BondPair) -> tuple[float, float]:
        """Return the current numeric ``(k, r0)`` for a registered pair."""

        canonical_pair = _validate_pair(pair)
        try:
            index = self._pair_to_bond_index[canonical_pair]
        except KeyError as exc:
            raise KeyError(f"candidate bond is not registered: {canonical_pair}") from exc
        left, right, parameters = self._force.getBondParameters(index)
        if (left, right) != canonical_pair:
            raise RuntimeError("fixed-index candidate registry was externally mutated")
        return float(parameters[0]), float(parameters[1])

    def active_pairs_from_parameters(self) -> tuple[BondPair, ...]:
        """Inspect force parameters and return all pairs whose ``k`` is nonzero."""

        active: list[BondPair] = []
        for pair in self._candidate_pairs:
            k_value, _ = self.bond_parameters(pair)
            if k_value != 0.0:
                active.append(pair)
        return tuple(active)

    def assert_invariants(self) -> None:
        """Reject endpoint mutation or an invalid bound/unbound active count."""

        if self._force.getNumBonds() != len(self._fixed_endpoints):
            raise RuntimeError("candidate force bond count changed after registration")
        for index, expected_pair in enumerate(self._fixed_endpoints):
            left, right, parameters = self._force.getBondParameters(index)
            if (left, right) != expected_pair:
                raise RuntimeError("fixed-index candidate registry was externally mutated")
            k_value = float(parameters[0])
            r0_value = float(parameters[1])
            expected_k = self._k_active if expected_pair == self._active_pair else 0.0
            if k_value != expected_k:
                raise RuntimeError(
                    "candidate force violates the exactly-one-active/zero-when-unbound invariant"
                )
            if r0_value != self._r0_nm:
                raise RuntimeError("candidate force r0 was externally mutated")
        expected_active = () if self._active_pair is None else (self._active_pair,)
        if self.active_pairs_from_parameters() != expected_active:
            raise RuntimeError(
                "candidate force violates the exactly-one-active/zero-when-unbound invariant"
            )

    def set_active_pair(
        self,
        context: openmm.Context,
        pair: BondPair | None,
    ) -> bool:
        """Activate ``pair`` (or unbind with ``None``) in one Context update.

        Returns ``True`` when an upload occurred and ``False`` for an idempotent
        request of the already-active pair.
        """

        new_pair = None if pair is None else _validate_pair(pair)
        if new_pair is not None and new_pair not in self._pair_to_bond_index:
            raise KeyError(f"candidate bond is not registered: {new_pair}")
        self.assert_invariants()
        if new_pair == self._active_pair:
            return False

        old_pair = self._active_pair
        old_index = None if old_pair is None else self._pair_to_bond_index[old_pair]
        new_index = None if new_pair is None else self._pair_to_bond_index[new_pair]
        if old_pair is not None and old_index is not None:
            self._force.setBondParameters(old_index, *old_pair, (0.0, self._r0_nm))
        if new_pair is not None and new_index is not None:
            self._force.setBondParameters(
                new_index,
                *new_pair,
                (self._k_active, self._r0_nm),
            )
        self._active_pair = new_pair
        try:
            self.assert_invariants()
            self._upload_parameters(context)
        except Exception:
            if old_pair is not None and old_index is not None:
                self._force.setBondParameters(
                    old_index,
                    *old_pair,
                    (self._k_active, self._r0_nm),
                )
            if new_pair is not None and new_index is not None:
                self._force.setBondParameters(
                    new_index,
                    *new_pair,
                    (0.0, self._r0_nm),
                )
            self._active_pair = old_pair
            raise
        self._upload_count += 1
        return True

    def disable(self, context: openmm.Context) -> bool:
        """Set every preallocated candidate stiffness to zero after unbinding."""

        return self.set_active_pair(context, None)

    def _upload_parameters(self, context: openmm.Context) -> None:
        """Single upload seam kept separate so tests can count actual calls."""

        self._force.updateParametersInContext(context)
