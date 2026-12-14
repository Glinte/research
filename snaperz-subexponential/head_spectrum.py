"""Rank obstructions from countdowns on the primitive canonical lap."""

from itertools import combinations
from math import gcd, prod

from linear_orbit_obstruction import factor_integer


def _weights(period):
    weights = sorted((prime - 1) * prime ** (a - 1)
                     for prime, a in factor_integer(period).items())
    if len(weights) > 1 and weights[0] == 1:
        weights.pop(0)
    return weights


def pair_degree(period):
    """Minimum cyclotomic degree covering every pair of full prime powers.

    Each singleton must also be covered. The constant mode is excluded.
    """
    weights = _weights(period)
    if len(weights) < 2:
        return sum(weights)
    save = 4 if len(weights) > 2 and weights[:2] == [2, 2] else 0
    return sum(a * b for a, b in combinations(weights, 2)) - save


def triple_degree(period):
    """Lower bound on nonconstant degree from the triple-cover condition."""
    weights = _weights(period)
    if not weights:
        return 0
    largest = prod(weights[-3:])
    if len(weights) <= 3:
        return largest
    denominator = prod(weights[:4])
    numerator = max(denominator, sum(denominator // w for w in weights[:4]))
    total = sum(a * b * c for a, b, c in combinations(weights, 3))
    return max(largest, (total * denominator + numerator - 1) // numerator)


def digit_bound(period, base=2):
    """Characteristic-zero head dimension at one fixed digit cut."""
    if type(base) is not int or base < 2:
        raise ValueError("base must be at least two")
    if type(period) is not int or period < 1:
        raise ValueError("positive period required")
    q = period
    while (common := gcd(q, base)) != 1:
        q //= common
    return 1 + triple_degree(q)


def witness(heads, a, b):
    """An early nonzero mixed difference given one canonical head lap."""
    p = len(heads)
    if not 0 < a < p or not 0 < b < p:
        raise ValueError("two nonzero shifts modulo the period required")

    def mixed(t):
        return (heads[t] - heads[(t + a) % p] - heads[(t + b) % p]
                + heads[(t + a + b) % p])

    if mixed(0):
        return 0
    t = heads[(a + b) % p]
    assert 1 <= t <= heads[0] - 2 and mixed(t)
    return t
