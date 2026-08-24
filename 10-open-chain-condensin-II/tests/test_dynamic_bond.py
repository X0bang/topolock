from __future__ import annotations

import unittest

import openmm
from openmm import unit

from condensin_ii.dynamic_bond import (
    FixedIndexBondRegistry,
    canonical_candidate_pairs,
    make_inactive_candidate_force,
)


PAIRS = ((1, 6), (2, 5), (0, 7))


def make_context(
    registry: FixedIndexBondRegistry,
    *,
    n_particles: int = 8,
) -> tuple[openmm.System, openmm.VerletIntegrator, openmm.Context]:
    system = openmm.System()
    for _ in range(n_particles):
        system.addParticle(1.0)
    system.addForce(registry.force)
    integrator = openmm.VerletIntegrator(0.001)
    context = openmm.Context(
        system,
        integrator,
        openmm.Platform.getPlatformByName("Reference"),
    )
    positions = [openmm.Vec3(index * 0.2, 0.0, 0.0) for index in range(n_particles)]
    context.setPositions(positions)
    return system, integrator, context


class CountingRegistry(FixedIndexBondRegistry):
    def __init__(self, *args: object, **kwargs: object) -> None:
        self.actual_upload_calls = 0
        super().__init__(*args, **kwargs)

    def _upload_parameters(self, context: openmm.Context) -> None:
        self.actual_upload_calls += 1
        super()._upload_parameters(context)


class FailingRegistry(FixedIndexBondRegistry):
    def _upload_parameters(self, context: openmm.Context) -> None:
        raise RuntimeError("injected upload failure")


class RegistryTests(unittest.TestCase):
    def make_registry(self, **overrides: object) -> FixedIndexBondRegistry:
        values: dict[str, object] = {
            "candidate_pairs": PAIRS,
            "initial_active_pair": (1, 6),
            "k_active_kj_mol_nm2": 40.0,
            "r0_nm": 0.5,
            "force_group": 29,
        }
        values.update(overrides)
        return FixedIndexBondRegistry(**values)

    def test_registry_is_canonical_and_exactly_one_active(self) -> None:
        registry = self.make_registry()
        self.assertEqual(registry.candidate_pairs, ((0, 7), (1, 6), (2, 5)))
        self.assertEqual(dict(registry.pair_to_bond_index), {(0, 7): 0, (1, 6): 1, (2, 5): 2})
        self.assertEqual(registry.active_pairs_from_parameters(), ((1, 6),))
        self.assertEqual(registry.force_group, 29)
        self.assertEqual(registry.force.getEnergyFunction(), "0.5*k*(r-r0)^2")
        self.assertEqual(registry.force.getNumPerBondParameters(), 2)
        self.assertEqual(registry.force.getPerBondParameterName(0), "k")
        self.assertEqual(registry.force.getPerBondParameterName(1), "r0")
        registry.assert_invariants()

    def test_update_preserves_indices_and_uploads_exactly_once(self) -> None:
        registry = CountingRegistry(
            PAIRS,
            initial_active_pair=(1, 6),
            k_active_kj_mol_nm2=40.0,
            r0_nm=0.5,
            force_group=29,
        )
        _, integrator, context = make_context(registry)
        try:
            endpoints_before = tuple(
                registry.force.getBondParameters(index)[:2]
                for index in range(registry.force.getNumBonds())
            )
            changed = registry.set_active_pair(context, (2, 5))
            endpoints_after = tuple(
                registry.force.getBondParameters(index)[:2]
                for index in range(registry.force.getNumBonds())
            )
            self.assertTrue(changed)
            self.assertEqual(endpoints_after, endpoints_before)
            self.assertEqual(registry.actual_upload_calls, 1)
            self.assertEqual(registry.upload_count, 1)
            self.assertEqual(registry.active_pairs_from_parameters(), ((2, 5),))
            self.assertEqual(registry.bond_parameters((1, 6)), (0.0, 0.5))
            self.assertEqual(registry.bond_parameters((2, 5)), (40.0, 0.5))

            changed = registry.set_active_pair(context, (2, 5))
            self.assertFalse(changed)
            self.assertEqual(registry.actual_upload_calls, 1)
            self.assertEqual(registry.upload_count, 1)
        finally:
            del context
            del integrator

    def test_force_group_energy_moves_with_active_pair(self) -> None:
        registry = self.make_registry(k_active_kj_mol_nm2=40.0, r0_nm=0.5)
        _, integrator, context = make_context(registry)
        try:
            energy_before = context.getState(
                getEnergy=True,
                groups={registry.force_group},
            ).getPotentialEnergy()
            expected_before = 0.5 * 40.0 * (1.0 - 0.5) ** 2
            self.assertAlmostEqual(
                energy_before.value_in_unit(unit.kilojoule_per_mole),
                expected_before,
                places=12,
            )

            registry.set_active_pair(context, (2, 5))
            energy_after = context.getState(
                getEnergy=True,
                groups={registry.force_group},
            ).getPotentialEnergy()
            expected_after = 0.5 * 40.0 * (0.6 - 0.5) ** 2
            self.assertAlmostEqual(
                energy_after.value_in_unit(unit.kilojoule_per_mole),
                expected_after,
                places=12,
            )
        finally:
            del context
            del integrator

    def test_disable_and_rebind_use_one_upload_each(self) -> None:
        registry = CountingRegistry(
            PAIRS,
            initial_active_pair=(1, 6),
            k_active_kj_mol_nm2=40.0,
            r0_nm=0.5,
        )
        _, integrator, context = make_context(registry)
        try:
            self.assertTrue(registry.disable(context))
            self.assertIsNone(registry.active_pair)
            self.assertEqual(registry.active_pairs_from_parameters(), ())
            self.assertEqual(registry.actual_upload_calls, 1)
            self.assertFalse(registry.disable(context))
            self.assertEqual(registry.actual_upload_calls, 1)

            self.assertTrue(registry.set_active_pair(context, (2, 5)))
            self.assertEqual(registry.active_pair, (2, 5))
            self.assertEqual(registry.active_pairs_from_parameters(), ((2, 5),))
            self.assertEqual(registry.actual_upload_calls, 2)
        finally:
            del context
            del integrator

    def test_disable_rolls_back_force_state_after_upload_failure(self) -> None:
        registry = FailingRegistry(
            PAIRS,
            initial_active_pair=(1, 6),
            k_active_kj_mol_nm2=40.0,
            r0_nm=0.5,
        )
        _, integrator, context = make_context(registry)
        try:
            with self.assertRaisesRegex(RuntimeError, "injected upload failure"):
                registry.disable(context)
            self.assertEqual(registry.active_pair, (1, 6))
            self.assertEqual(registry.active_pairs_from_parameters(), ((1, 6),))
            self.assertEqual(registry.upload_count, 0)
        finally:
            del context
            del integrator

    def test_external_endpoint_mutation_is_detected_before_upload(self) -> None:
        registry = self.make_registry()
        index = registry.pair_to_bond_index[(0, 7)]
        _, _, parameters = registry.force.getBondParameters(index)
        registry.force.setBondParameters(index, 0, 6, parameters)
        with self.assertRaisesRegex(RuntimeError, "externally mutated"):
            registry.assert_invariants()

    def test_external_k_mutation_breaks_exactly_one_active_invariant(self) -> None:
        registry = self.make_registry()
        pair = (0, 7)
        index = registry.pair_to_bond_index[pair]
        registry.force.setBondParameters(index, *pair, (1.0, registry.r0_nm))
        with self.assertRaisesRegex(RuntimeError, "exactly-one-active"):
            registry.assert_invariants()

    def test_unknown_pair_is_rejected_without_changing_force(self) -> None:
        registry = self.make_registry()
        _, integrator, context = make_context(registry)
        try:
            before = registry.active_pairs_from_parameters()
            with self.assertRaisesRegex(KeyError, "not registered"):
                registry.set_active_pair(context, (3, 4))
            self.assertEqual(registry.active_pairs_from_parameters(), before)
            self.assertEqual(registry.upload_count, 0)
        finally:
            del context
            del integrator

    def test_registry_hash_is_order_independent(self) -> None:
        first = self.make_registry()
        second = self.make_registry(candidate_pairs=tuple(reversed(PAIRS)))
        self.assertEqual(first.registry_sha256, second.registry_sha256)


class InactiveEquivalenceTests(unittest.TestCase):
    @staticmethod
    def make_nonbonded_system(*, with_candidates: bool) -> openmm.System:
        system = openmm.System()
        nonbonded = openmm.NonbondedForce()
        for index in range(4):
            system.addParticle(12.0)
            charge = (-1.0 if index % 2 else 1.0) * unit.elementary_charge
            nonbonded.addParticle(charge, 0.25 * unit.nanometer, 0.5 * unit.kilojoule_per_mole)
        nonbonded.setNonbondedMethod(openmm.NonbondedForce.NoCutoff)
        system.addForce(nonbonded)
        if with_candidates:
            system.addForce(
                make_inactive_candidate_force(
                    ((0, 2), (1, 3)),
                    r0_nm=0.4,
                    force_group=30,
                )
            )
        return system

    @staticmethod
    def energy_and_forces(system: openmm.System) -> tuple[float, tuple[tuple[float, ...], ...]]:
        integrator = openmm.VerletIntegrator(0.001)
        context = openmm.Context(
            system,
            integrator,
            openmm.Platform.getPlatformByName("Reference"),
        )
        positions = [
            openmm.Vec3(0.0, 0.0, 0.0),
            openmm.Vec3(0.4, 0.1, 0.0),
            openmm.Vec3(0.8, -0.1, 0.2),
            openmm.Vec3(1.2, 0.2, -0.1),
        ]
        context.setPositions(positions)
        state = context.getState(getEnergy=True, getForces=True)
        energy = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        forces_quantity = state.getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole / unit.nanometer
        )
        forces = tuple(tuple(float(component) for component in row) for row in forces_quantity)
        del context
        del integrator
        return energy, forces

    def test_k_zero_candidates_match_system_with_no_candidate_force(self) -> None:
        baseline = self.make_nonbonded_system(with_candidates=False)
        candidates = self.make_nonbonded_system(with_candidates=True)
        baseline_energy, baseline_forces = self.energy_and_forces(baseline)
        candidate_energy, candidate_forces = self.energy_and_forces(candidates)
        self.assertEqual(candidate_energy, baseline_energy)
        self.assertEqual(candidate_forces, baseline_forces)

        baseline_nonbonded = baseline.getForce(0)
        candidate_nonbonded = candidates.getForce(0)
        self.assertEqual(baseline_nonbonded.getNumExceptions(), 0)
        self.assertEqual(candidate_nonbonded.getNumExceptions(), 0)


class ValidationTests(unittest.TestCase):
    def test_candidate_validation(self) -> None:
        invalid_candidates = (
            (),
            ((1, 2), (1, 2)),
            ((2, 1),),
            ((1, 1),),
            ((-1, 2),),
            ((1.0, 2),),
        )
        for candidates in invalid_candidates:
            with self.subTest(candidates=candidates), self.assertRaises(ValueError):
                canonical_candidate_pairs(candidates)

    def test_registry_parameter_validation(self) -> None:
        invalid_overrides = (
            {"initial_active_pair": (3, 4)},
            {"k_active_kj_mol_nm2": 0.0},
            {"k_active_kj_mol_nm2": float("nan")},
            {"r0_nm": 0.0},
            {"r0_nm": float("inf")},
            {"force_group": -1},
            {"force_group": 32},
        )
        for overrides in invalid_overrides:
            with self.subTest(overrides=overrides), self.assertRaises(ValueError):
                RegistryTests().make_registry(**overrides)


if __name__ == "__main__":
    unittest.main()
