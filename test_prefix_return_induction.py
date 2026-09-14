from itertools import product
from random import Random

import pytest

from prefix_return_induction import (UNKNOWN, ZERO, eight_zero_certificate,
    octet_at, octet_count, octet_decode, octet_return, prefix_injections,
    prefix_sweep)
from snaperz import reference_count, states, sweep
from weighted_return import decode, injection_power, return_step


def contains(interval, value):
    return interval[0] <= value and (interval[1] is None or value <= interval[1])


def test_abstract_sweep_covers_terminal_and_extended_prefixes():
    intervals = [ZERO, (1, 1), (2, 2), (0, 1), (1, 3), (2, None), UNKNOWN]
    for prefix in product(intervals, repeat=3):
        got = prefix_sweep(prefix)
        choices = [[a for a in range(5) if contains(interval, a)] for interval in prefix]
        for sample in product(*choices):
            for suffix in ((), (0,), (1,), (3, 2)):
                image = sweep(sample + suffix)
                assert all(contains(interval, a) for interval, a in zip(got, image))


def test_abstract_variable_injections_cover_arbitrary_counts_and_endpoints():
    rng = Random(8361)
    for _ in range(300):
        sample = tuple(rng.randrange(5) for _ in range(rng.randrange(1, 8)))
        prefix = tuple((a, a + rng.randrange(3)) for a in sample)
        lower = rng.randrange(8)
        got = prefix_injections(prefix, (lower, None))
        for suffix in ((), (0, 0), (3, 1)):
            for time in (lower, lower + 1, lower + 10, 10**30):
                image = injection_power(sample + suffix, time)
                assert all(contains(interval, a) for interval, a in zip(got, image))


def test_universal_certificate_closes_including_an_arbitrary_suffix():
    certificate = eight_zero_certificate()
    assert certificate[0] == certificate[-1]
    rng = Random(9051)
    for _ in range(500):
        physical = (rng.randrange(9, 100),) + (0,) * 8 + tuple(
            rng.randrange(15) for _ in range(rng.randrange(12)))
        section = (physical[0] - 2,) + physical[2:]
        for enclosure in certificate:
            assert all(contains(interval, a) for interval, a in zip(enclosure, section))
            section, _ = return_step(section)


@pytest.mark.parametrize("reduced_width", range(1, 8))
def test_exact_first_return_and_random_access_on_all_small_catalan_inputs(reduced_width):
    images = set()
    for reduced in states(reduced_width):
        initial = octet_decode(reduced)
        after, duration = octet_return(reduced)
        images.add(after)
        current = initial
        assert duration == reduced[0] + 30
        for time in range(1, duration + 1):
            current = sweep(current)
            in_section = current[0] >= 9 and current[1:9] == (0,) * 8
            assert in_section == (time == duration)
            if time in (1, duration // 2, duration - 1, duration):
                assert octet_at(reduced, time) == current
        assert current == octet_decode(after)
    assert images == set(states(reduced_width))


@pytest.mark.parametrize("width", range(9, 31))
def test_full_canonical_count(width):
    got = octet_count(width)
    assert got["status"] == "complete"
    assert all(got[k] == v for k, v in reference_count(width).items())
    assert got["inner_Q_returns"] == 8 * got["blocks"]


def test_reduced_map_is_not_a_power_of_the_original_map():
    # Every power of A_3 has only fixed points or 5-cycles.
    root = (3, 0, 0)
    other, _ = octet_return(root)
    assert other != root
    assert octet_return(other)[0] == root


def test_natural_next_doubling_fails_on_an_actual_canonical_input():
    state = (14,) + (0,) * 14  # section encoding of R_16
    for _ in range(16):
        state, _ = return_step(state)
    assert decode(state) == (10, 0, 0, 0, 0, 0, 0, 0, 0, 3, 1, 0, 2, 0, 0, 0)
    state = (15,) + (0,) * 15  # section encoding of R_17
    for _ in range(16):
        state, _ = return_step(state)
    assert decode(state) == (10, 0, 0, 0, 0, 0, 0, 0, 0, 3, 1, 0, 2, 0, 0, 0, 1)


def test_work_limit_has_no_period_or_pulse_claim():
    result = octet_count(35, 1)
    assert result["status"] == "block_limit"
    assert "period" not in result and "pulses" not in result
