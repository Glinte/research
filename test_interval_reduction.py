import pytest

from interval_reduction import count_from_interval_cardinalities
from snaperz import height, reference_count, states, sweep


@pytest.mark.parametrize("n", range(1, 8))
def test_three_count_reduction_against_explicit_predecessor_sets(n):
    # Deliberately slow test oracle; this does not supply a fast compiler.
    domain = list(states(n))
    inverse = {sweep(x): x for x in domain}
    root = (n,) + (0,) * (n - 1)
    calls = []

    def interval(length):
        result, x = set(), root
        for _ in range(length):
            result.add(x)
            x = inverse[x]
        return result

    def cardinality(length):
        calls.append(("all", length))
        return len(interval(length))

    def height_one_count(length):
        calls.append(("height", length))
        return sum(height(x) == 1 for x in interval(length))

    assert count_from_interval_cardinalities(n, cardinality, height_one_count) == reference_count(n)
    assert len(calls) in (1, 3)
