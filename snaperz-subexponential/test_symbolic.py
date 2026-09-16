import itertools

import pytest

from snaperz import catalan_number, reference_count, states, sweep
from symbolic import SymbolicCounter


@pytest.mark.parametrize("n", range(1, 8))
def test_reference_permutation(n):
    domain = set(states(n))
    assert len(domain) == catalan_number(n)
    assert {sweep(x) for x in domain} == domain
    x = (n,) + (0,) * (n - 1)
    for _ in range(n - 1):
        x = sweep(x)
    assert x == (1,) * n


@pytest.mark.parametrize("order", ["coordinate", "reverse", "bitplane"])
@pytest.mark.parametrize("n", range(1, 6))
def test_powers_and_interval_predicates(n, order):
    counter = SymbolicCounter(n, order)
    domain = list(states(n))
    for k in range(5):
        for x in domain:
            expected = x
            hit = False
            for _ in range(1 << k):
                hit |= expected == counter.root
                expected = sweep(expected)
            assert counter.jump(k, x) == expected
            assert counter.evaluate(counter.hits[k], x) == hit
        if k < 4:
            counter.double()


@pytest.mark.parametrize("n", range(1, 4))
def test_invalid_encodings_are_absorbed(n):
    counter = SymbolicCounter(n)
    domain = set(states(n))
    for x in itertools.product(range(1 << counter.width), repeat=n):
        valid = x in domain
        assert counter.evaluate(counter.domain, x) == valid
        if not valid:
            assert counter.jump(0, x) == (0,) * n
            assert not counter.evaluate(counter.hits[0], x)


@pytest.mark.parametrize("order", ["coordinate", "reverse", "bitplane"])
@pytest.mark.parametrize("n", range(1, 8))
def test_exact_counts(n, order):
    assert SymbolicCounter(n, order).count() == reference_count(n)


def test_counter_does_not_call_reference_orbit_enumerator(monkeypatch):
    import snaperz

    def forbidden(*args):
        raise AssertionError("symbolic counter must not enumerate states/orbits")

    monkeypatch.setattr(snaperz, "states", forbidden)
    monkeypatch.setattr(snaperz, "reference_count", forbidden)
    # Independent known regression: exercises the midpoint/winner branch.
    expected = reference_count(6)
    assert SymbolicCounter(6).count() == expected


@pytest.mark.parametrize("order", ["coordinate", "reverse", "bitplane"])
def test_early_mask_has_identical_total_transition(order):
    # Compare the entire Boolean functions, including invalid encodings.
    late = SymbolicCounter(5, order)
    early = SymbolicCounter(5, order, mask_early=True)
    for a, b in zip(late.powers[0], early.powers[0]):
        assert a == early.bdd.copy(b, late.bdd)
