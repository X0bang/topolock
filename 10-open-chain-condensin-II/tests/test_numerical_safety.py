from condensin_ii.numerical_safety import synthetic_crossing_gate


def test_synthetic_crossing_stress_gate_passes_all_independent_checks():
    result = synthetic_crossing_gate()

    assert result.transverse_detected
    assert result.coplanar_detected
    assert result.near_miss_rejected
    assert result.time_reversal_consistent
    assert result.cadence_halving_consistent
    assert result.passed
