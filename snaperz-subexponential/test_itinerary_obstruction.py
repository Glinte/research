from collections import defaultdict
from itertools import combinations

import pytest

from execution_constructor import WordConstructor
from itinerary_obstruction import (audit_signatures, grammar_rule_lower_bound,
                                   labelled_sweep, separation_potential)
from snaperz import states


@pytest.mark.parametrize("n", range(2, 9))
def test_potential_decreases_for_every_pair_sharing_one_sweep(n):
    groups = defaultdict(list)
    for state in states(n):
        end, events = labelled_sweep(state)
        groups[events].append((state, end))
    for group in groups.values():
        for (x, next_x), (y, next_y) in combinations(group, 2):
            before = separation_potential(x, y)
            after = separation_potential(next_x, next_y)
            assert 1 <= before <= 2 * n - 3
            assert after == before - 1


@pytest.mark.parametrize("n", range(2, 9))
def test_all_small_state_itineraries_are_distinct(n):
    result = audit_signatures(n)
    assert result["max_common_sweeps"] < result["distinguishing_sweeps"]
    # Sharpness is checked only at these finite lengths, not claimed for all n.
    assert result["max_common_sweeps"] == 2 * n - 4


@pytest.mark.parametrize("n", range(3, 15))
def test_successful_grammars_respect_the_lower_bound(n):
    result = WordConstructor(n).run()
    assert result["status"] == "verified"
    assert result["grammar_rules"] >= grammar_rule_lower_bound(n, result["period"])


def test_binary_grammar_substring_bound_independently():
    # Expand small independently generated DAGs and check the counting lemma.
    words = ["a", "b"]
    for left, right in ((0, 1), (2, 0), (2, 3), (4, 4), (3, 5), (6, 5)):
        words.append(words[left] + words[right])
        word = words[-1]
        binary_rules = len(words) - 2
        for width in range(2, len(word) + 1):
            distinct = {word[i:i + width] for i in range(len(word) - width + 1)}
            assert len(distinct) <= binary_rules * (width - 1)


def test_potential_rejects_outside_its_domain():
    for x, y in (((2, 0), (2, 0)), ((1, 0), (0, 1)), ((1,), (2, 0))):
        with pytest.raises(ValueError):
            separation_potential(x, y)
