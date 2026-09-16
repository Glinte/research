from random import Random

import pytest

from affine_return_acceleration import accelerated_count
from nested_return_blocks import (Constructor, RootFound, compose, leaf,
                                  modular_face_power, nested_count, power)
from snaperz import sweep
from weighted_return import decode, return_step


def test_leaf_guards_on_other_inputs_and_masses():
    rng = Random(409)
    checked = 0
    for size in range(2, 13):
        for _ in range(80):
            sample = tuple(rng.randrange(12) for _ in range(size))
            block = leaf(sample)
            for _ in range(8):
                state = tuple(rng.randrange(lo, min(hi, lo + 8) + 1) if hi is not None
                              else rng.randrange(lo, lo + 9)
                              for lo, hi in zip(block.summary.lower, block.summary.upper))
                assert block.summary.accepts(state)
                after, weight = return_step(state)
                assert block.summary.endpoint(state) == after
                assert block.summary.duration(state) == weight
                checked += 1
    assert checked == 7040


def test_composition_preserves_guards_duration_endpoint_and_root_marker():
    rng = Random(719)
    for _ in range(100):
        initial = tuple(rng.randrange(5) for _ in range(rng.randrange(2, 9)))
        current, duration, largest = initial, 0, -1
        block = None
        for _ in range(rng.randrange(2, 30)):
            next_block = leaf(current)
            block = next_block if block is None else compose(block, next_block)
            current, weight = return_step(current)
            duration += weight
            largest = max(largest, current[0])
        assert block.summary.accepts(initial)
        assert block.summary.endpoint(initial) == current
        assert block.summary.duration(initial) == duration
        assert block.summary.maximum_endpoint_first(initial) == largest
        assert block.summary.has_root(initial) == (largest == sum(initial))
        physical = decode(initial)
        checkpoints = {0, duration // 2, duration}
        for time in range(duration + 1):
            if time in checkpoints:
                assert block.at(initial, time) == physical
            physical = sweep(physical)


def test_arithmetic_power_and_root_marker_without_phase_enumeration():
    state = (7, 2)
    repetitions = 10**60 + 7
    block = power(leaf(state), repetitions)
    assert block.summary.accepts(state)
    assert block.summary.endpoint(state) == state[::-1]
    assert block.summary.duration(state) == (repetitions // 2) * 13 + 9
    assert block.summary.maximum_endpoint_first(state) == 7
    assert not block.summary.has_root(state)
    assert block.at(state, block.summary.duration(state)) == decode(state[::-1])


def test_root_extraction_truncates_an_arithmetic_block():
    root = (7, 0)
    huge = power(leaf(root), 10**50)
    constructor = Constructor(root, 10, 10, 10, 10)
    with pytest.raises(RootFound):
        constructor.use(huge)
    assert constructor.current == root
    assert constructor.returns == 2
    assert constructor.elapsed == 11


@pytest.mark.parametrize("width", range(3, 31))
def test_canonical_counts_against_independent_weighted_counter(width):
    result = nested_count(width)
    expected = accelerated_count(width)
    assert result["status"] == "exact"
    assert result["period"] == expected["period"]
    assert result["midpoint"] == expected["midpoint"]
    assert result["pulses"] == expected["pulses"]
    assert (result["statistics"]["leaf_constructions"]
            + result["statistics"]["represented_returns_from_cache"]
            == result["section_returns"])


@pytest.mark.parametrize("mass", [1000, 10**6, 10**12, 10**30])
def test_nested_large_mass_control(mass):
    result = nested_count(12, mass, max_level=160)
    expected = accelerated_count(12, mass, max_explicit=1000, max_cycle=256)
    assert result["status"] == "exact"
    assert result["period"] == expected["period"]
    assert result["midpoint"] == expected["midpoint"]
    assert result["statistics"]["leaf_constructions"] < 100
    assert result["statistics"]["compositions"] < 2000
    assert "pulses" not in result


@pytest.mark.parametrize("budget", [{"max_leaves": 1}, {"max_compositions": 1},
                                    {"max_guard_checks": 1}, {"max_level": 1}])
def test_budget_progress_is_exact_and_contains_no_unreported_root(budget):
    result = nested_count(35, **budget)
    assert result["status"] in ("work_limit", "return_limit")
    assert "period" not in result
    current, elapsed = (33,) + (0,) * 33, 0
    for _ in range(result["section_returns"]):
        current, weight = return_step(current)
        elapsed += weight
        assert current != (33,) + (0,) * 33
    assert current == result["current_section"]
    assert elapsed == result["elapsed_sweeps"]


@pytest.mark.parametrize("size", [4, 5, 12, 30, 34, 49])
def test_modular_wrap_identity_and_its_canonical_domain_failure(size):
    for mass in range(1, 20):
        for first in range(1, mass + 1):
            initial = (0,) * (size - 2) + (first, mass - first)
            current = initial
            for time in range(2 * mass + 1):
                result = modular_face_power(initial, time)
                assert result["endpoint"] == current
                assert result["duration"] == 2 * time
                current, duration = return_step(current)
                assert duration == 2
            assert sum(decode(initial)[:3]) == 2 < 3
            assert not result["canonical_admissible"]
    enormous = modular_face_power((0,) * (size - 2) + (2, 7), 10**100)
    assert enormous["duration"] == 2 * 10**100


def test_modular_face_rejects_canonical_root():
    for width in (31, 35, 50):
        with pytest.raises(ValueError):
            modular_face_power((width - 2,) + (0,) * (width - 2), 100)
