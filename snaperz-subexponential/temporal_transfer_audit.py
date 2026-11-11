"""Finite exact checks of the temporal-transfer lower bound, not a solver."""

import json
from random import Random

from modular_rank import PrimeSystem
from root_flux_relations import root_two_column_count
from snaperz import sweep


def hankel_rank(sequence, size, shift, prime):
    if size < 1 or shift < 0 or len(sequence) < 2 * size - 1 + shift:
        raise ValueError("insufficient samples for the requested Hankel matrix")
    system = PrimeSystem(size, prime)
    for i in range(size):
        system.add({j: sequence[i + j + shift] for j in range(size)
                    if sequence[i + j + shift] % prime})
    return len(system.pivots)


def duration_series(dimension, edges, initial, final, horizon, prime=None):
    """Expand a small labelled graph literally; positive delays only.

    Each edge is (source, target, duration, signed_weight). All construction
    and elapsed-time expansion here are diagnostic work, not acceleration.
    """
    if dimension < 1 or horizon < 0 or not 0 <= initial < dimension or not 0 <= final < dimension:
        raise ValueError("invalid graph dimensions or boundary vertices")
    if any(not (0 <= i < dimension and 0 <= j < dimension and delay >= 1)
           for i, j, delay, _ in edges):
        raise ValueError("invalid edge or nonpositive duration")
    vectors = [[0] * dimension for _ in range(horizon + 1)]
    vectors[0][initial] = 1
    for time in range(1, horizon + 1):
        for source, target, delay, weight in edges:
            if delay <= time:
                vectors[time][target] += weight * vectors[time - delay][source]
        if prime is not None:
            vectors[time] = [value % prime for value in vectors[time]]
    return [row[final] for row in vectors]


def first_positive_support(sequence):
    return next((t for t, value in enumerate(sequence[1:], 1) if value), None)


def canonical_trace(width):
    root = (width,) + (0,) * (width - 1)
    current, period = sweep(root), 1
    while current != root:
        current = sweep(current)
        period += 1
    sequence = []
    for _ in range(2 * period + 1):
        sequence.append(int(current == root))
        current = sweep(current)
    return period, sequence


def audit():
    rng = Random(20261106)
    primes = (2, 3, 5, 101)
    delayed_cases = 0
    for period in range(1, 33):
        for prime in primes:
            # Later values are arbitrary, not assumed to be a periodic marker.
            sequence = ([rng.randrange(prime)] + [0] * (period - 1)
                        + [rng.randrange(1, prime)]
                        + [rng.randrange(prime) for _ in range(period)])
            assert hankel_rank(sequence, period, 1, prime) == period
            sequence[0] = 0
            assert hankel_rank(sequence, period + 1, 0, prime) == period + 1
            delayed_cases += 1

    canonical = []
    for width in range(1, 15):
        period, sequence = canonical_trace(width)
        assert sequence == [int(t % period == 0) for t in range(len(sequence))]
        ranks = {str(prime): hankel_rank(sequence, period, 1, prime) for prime in primes}
        assert set(ranks.values()) == {period}
        primitive = [int(t == period) for t in range(2 * period + 1)]
        primitive_ranks = {str(prime): hankel_rank(primitive, period + 1, 0, prime)
                           for prime in primes}
        assert set(primitive_ranks.values()) == {period + 1}
        canonical.append({"width": width, "period": period, "return_ranks": ranks,
                          "primitive_first_return_ranks": primitive_ranks,
                          "literal_sweep_evaluations": 3 * period + 1})

    transfer_cases = empty_cases = 0
    for dimension in range(1, 6):
        for maximum_delay in range(1, 5):
            for _ in range(12):
                edges = [(i, j, rng.randrange(1, maximum_delay + 1), rng.randrange(-2, 3))
                         for i in range(dimension) for j in range(dimension)]
                initial, final = rng.randrange(dimension), rng.randrange(dimension)
                for prime in (None, 2, 3, 5):
                    sequence = duration_series(dimension, edges, initial, final,
                                               4 * dimension * maximum_delay, prime)
                    first = first_positive_support(sequence)
                    if first is None:
                        empty_cases += 1
                    else:
                        bound = dimension * maximum_delay
                        if sequence[0] == 0:
                            bound = (dimension - 1) * maximum_delay
                        assert first <= bound
                    transfer_cases += 1

    # Small dimension alone does not bound a binary-encoded duration label.
    long_delay = 257
    sequence = duration_series(1, [(0, 0, long_delay, 1)], 0, 0, 2 * long_delay)
    assert sequence == [int(t % long_delay == 0) for t in range(len(sequence))]
    delay_ranks = {str(prime): hankel_rank(sequence, long_delay, 1, prime)
                   for prime in primes}
    assert set(delay_ranks.values()) == {long_delay}

    partial = root_two_column_count(6, 8)
    period, sequence = canonical_trace(6)
    assert partial == 1 and period == 14 and sequence[8] == 0
    return {
        "scope": "finite audits of a proved representation bound; no accelerated count",
        "arbitrary_after_first_return_cases": delayed_cases,
        "canonical_rank_witnesses": canonical,
        "signed_polynomial_duration_transfers": transfer_cases,
        "transfers_with_no_observed_positive_support": empty_cases,
        "binary_delay_escape": {"dimension": 1, "degree": long_delay,
                                "first_positive_return": long_delay,
                                "temporal_hankel_ranks": delay_ranks},
        "partial_relation_counterexample": {"width": 6, "candidate_time": 8,
                                            "candidate_count": partial,
                                            "actual_primitive_period": period},
    }


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
