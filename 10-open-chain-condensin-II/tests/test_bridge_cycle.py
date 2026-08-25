import pytest

from condensin_ii.bridge_cycle import expand_step_event, one_sided_left_microsteps
from condensin_ii.motor import MotorConfig, MotorMode, precompute


def test_one_sided_left_microsteps_are_adjacent_and_exact():
    assert one_sided_left_microsteps((1200, 1225), 5) == (
        (1199, 1225),
        (1198, 1225),
        (1197, 1225),
        (1196, 1225),
        (1195, 1225),
    )


@pytest.mark.parametrize("step", [0, -1, True, 1.5])
def test_one_sided_left_microsteps_reject_invalid_step(step):
    with pytest.raises(ValueError):
        one_sided_left_microsteps((10, 20), step)


def test_one_sided_left_microsteps_respect_lower_endpoint():
    with pytest.raises(ValueError, match="outside"):
        one_sided_left_microsteps((2, 20), 3)


@pytest.mark.parametrize(
    ("mode", "expected"),
    [
        (MotorMode.ONE_SIDED_LEFT, ((9, 20), (8, 20), (7, 20), (6, 20), (5, 20))),
        (MotorMode.ONE_SIDED_RIGHT, ((10, 21), (10, 22), (10, 23), (10, 24), (10, 25))),
        (MotorMode.TWO_SIDED, ((9, 20), (9, 21), (8, 21), (8, 22), (7, 22))),
    ],
)
def test_expand_step_event_reaches_exact_motor_endpoint(mode, expected):
    config = MotorConfig(
        n_beads=40,
        initial_left=10,
        initial_right=20,
        mode=mode,
        total_step_beads=5,
        seed=3,
    )
    event = precompute(config, max_events=1).events[0]
    assert expand_step_event(event) == expected


def test_expand_step_event_returns_empty_for_terminal_event():
    config = MotorConfig(
        n_beads=40,
        initial_left=10,
        initial_right=20,
        mode=MotorMode.ONE_SIDED_LEFT,
        total_step_beads=5,
        unbind_after_updates=0,
        seed=3,
    )
    event = precompute(config, max_events=1).events[0]
    assert expand_step_event(event) == ()
