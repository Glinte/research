from math import comb

import pytest

from arithmetic_grammar_obstruction import (canonical_audit, grammar_bound,
    labelled_return, period_grammar_bound, saturation_state_bound)
from snaperz import states, sweep
from weighted_return import decode, return_step


@pytest.mark.parametrize("width", range(3, 10))
def test_macro_labels_against_physical_sweeps_on_every_small_section_state(width):
    by_label = {}
    saturated = 0
    for x in states(width):
        if x[0] < 2 or x[1] != 0:
            continue
        y = (x[0] - 2,) + x[2:]
        after, duration, label, _ = labelled_return(y)
        assert (after, duration) == return_step(y)
        current = x
        itinerary = []
        for _ in range(duration):
            branches = []
            a = list(current)
            for i in range(width - 1):
                branches.append(min(a[i], 2))
                if a[i] == 1:
                    a[i], a[i + 1] = a[i + 1] + 1, 0
                elif a[i] >= 2:
                    a[i] -= 1
                    a[i + 1] += 1
            itinerary.append(tuple(branches))
            current = sweep(current)
            assert tuple(a) == current
        assert current == decode(after)
        saturated += label[0]
        if not label[0]:
            word = tuple(itinerary)
            assert by_label.setdefault(label, word) == word
    assert saturated == width - 1 == saturation_state_bound(width)


@pytest.mark.parametrize("width", range(4, 9))
def test_nonsaturated_macro_windows_separate_all_section_states(width):
    signatures = {}
    for x in states(width):
        if x[0] < 2 or x[1] != 0:
            continue
        y = (x[0] - 2,) + x[2:]
        signature = []
        for _ in range(width - 1):
            y, _, label, _ = labelled_return(y)
            if label[0]:
                break
            signature.append(label)
        else:
            signature = tuple(signature)
            assert signature not in signatures
            signatures[signature] = x


@pytest.mark.parametrize("width", range(3, 31))
def test_canonical_window_audit(width):
    got = canonical_audit(width, 20000)
    assert got["status"] == "exact"
    assert got["saturated_visits"] <= width - 1
    assert got["all_nonsaturated_windows_distinct"]
    assert got["observed_saturation_grammar_bound"] >= got["grammar_rules_lower_bound"]
    assert period_grammar_bound(width, got["period"]) <= got["grammar_rules_lower_bound"]


def test_near_mass_exception_count_and_capped_trace():
    for width in range(3, 30):
        for excess in range(6):
            assert saturation_state_bound(width, width + excess) == comb(width + excess - 1, excess + 1)
    got = canonical_audit(35, 100)
    assert got["status"] == "return_limit"
    assert "period" not in got and "grammar_rules_lower_bound" not in got
    assert grammar_bound(31, 20000, 1) > grammar_bound(31, 20000)


def test_variable_length_saturation_label_really_covers_distinct_times():
    # Same finite gate branches, but an extra all-forward injection tick.
    first = labelled_return((98, 0, 0, 0, 0))
    second = labelled_return((99, 0, 0, 0, 0))
    assert first[2] == second[2]
    assert second[1] == first[1] + 1
