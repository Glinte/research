import pytest

from snaperz import reference_count, sweep
from weighted_return import (asymptotic_trace, decode, injection_power,
                             return_step, specialize, within_return)
from affine_return_acceleration import (Line, Repeat, accelerated_count)


def compositions(length, mass):
    if length == 1:
        yield (mass,)
    else:
        for a in range(mass + 1):
            for rest in compositions(length - 1, mass - a):
                yield (a,) + rest


@pytest.mark.parametrize("length", range(1, 6))
def test_injection_power_on_all_small_compositions(length):
    for mass in range(6):
        for x in compositions(length, mass):
            current = x
            for t in range(15):
                assert injection_power(x, t) == current
                current = sweep((current[0] + 1,) + current[1:])
            long = injection_power(x, 10**30)
            assert sum(long) == mass + 10**30
            assert sweep((long[0] + 1,) + long[1:]) == long[:-1] + (long[-1] + 1,)


@pytest.mark.parametrize("section_width", range(2, 6))
def test_first_return_and_all_internal_times(section_width):
    for mass in range(7):
        for y in compositions(section_width, mass):
            target, duration = return_step(y)
            current = decode(y)
            assert duration == current[0]
            for t in range(duration + 1):
                assert within_return(y, t) == current
                if 0 < t < duration:
                    assert current[1] > 0
                if t < duration:
                    current = sweep(current)
            assert current == decode(target)


def literal_period(width, mass):
    root = (mass,) + (0,) * (width - 1)
    orbit = [root]
    current = sweep(root)
    while current != root:
        orbit.append(current)
        current = sweep(current)
    return len(orbit), orbit[len(orbit) // 2] if len(orbit) % 2 == 0 else None


@pytest.mark.parametrize("width", range(3, 20))
def test_uniform_formulas_and_domain_enforcement(width):
    trace = asymptotic_trace(width, max_returns=3000)
    if trace["status"] != "formula":
        with pytest.raises(ValueError):
            specialize(trace, width)
        return
    if trace["min_mass"] > width:
        with pytest.raises(ValueError):
            specialize(trace, width)
    for mass in (trace["min_mass"], trace["min_mass"] + 1, trace["min_mass"] + 7):
        got = specialize(trace, mass)
        period, midpoint = literal_period(width, mass)
        assert got == {"period": period, "midpoint": midpoint}


@pytest.mark.parametrize("width", range(3, 31))
def test_accelerated_canonical_pulses(width):
    got = accelerated_count(width, max_explicit=10000)
    assert got["status"] == "exact"
    expected = reference_count(width)
    assert all(got[k] == v for k, v in expected.items())


@pytest.mark.parametrize("mass", [64, 100, 128, 192, 256, 512, 1000])
def test_guarded_jumps_against_literal_sweeps(mass):
    got = accelerated_count(12, mass, max_explicit=10000, with_blocks=True)
    assert got["status"] == "exact"
    expected_period, expected_midpoint = literal_period(12, mass)
    assert got["period"] == expected_period
    assert got["midpoint"] == expected_midpoint
    assert sum(b.duration for b in got["blocks"]) == expected_period
    if mass >= 128:
        assert got["statistics"]["jumps"] > 0
    # Check every represented block at its two ends and its middle.
    requested = {}
    offset = 0
    for block in got["blocks"]:
        for t in {0, block.duration // 2, block.duration - 1}:
            requested[offset + t] = block.at(t)
        offset += block.duration
    current = (mass,) + (0,) * 11
    for t in range(expected_period):
        if t in requested:
            assert requested[t] == current
        current = sweep(current)


def test_repeat_random_access_with_decreasing_weights():
    block = Repeat(((Line(5, -1), Line(0, 1)),), Line(7, -1), 4)
    expected = [within_return((5 - j, j), t)
                for j in range(1, 5) for t in range(7 - j)]
    assert block.duration == len(expected)
    assert [block.at(t) for t in range(block.duration)] == expected


def test_limits_do_not_produce_counts():
    got = accelerated_count(35, max_explicit=10)
    assert got["status"] == "return_limit"
    assert "period" not in got and "pulses" not in got
