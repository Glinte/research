from functools import lru_cache
from itertools import product

import pytest

from cut_reflection import inverse_sweep, opposite
from snaperz import states
from transposed_caps import (Lasso, canonical_lassos, direct_carrier_lasso,
                             extend, finite_transducer, is_catalan,
                             opposite_inverse, scan, universal_word)


@pytest.mark.parametrize('n', range(1, 9))
def test_cap_sweep_inverts_the_existing_opposite_implementation(n):
    for x in states(n):
        assert opposite(opposite_inverse(x)) == x
        assert opposite_inverse(opposite(x)) == x


def test_universal_words_match_the_existing_inverse_sweep():
    u = ()
    for n in range(31):
        assert universal_word(n) == u[::-1]
        assert is_catalan(u)
        for extra in (0, 1, 3):
            x = universal_word(n)
            for _ in range(extra):
                x, _ = finite_transducer(x)
            assert universal_word(n + extra)[:n] == x
        u = inverse_sweep(u + (1,))


@pytest.mark.parametrize('initial', range(9))
def test_emission_threshold_for_arbitrary_finite_input_words(initial):
    for length in range(7):
        for word in product(range(4), repeat=length):
            output, carry = scan(initial, word)
            assert sum(output) + carry == initial + sum(word)
            mass = sum(output)
            if mass < initial:
                assert output == (1,) * length and mass == length
                assert word == (0,) * length
            elif mass == initial:
                assert length >= initial
                assert output == (1,) * initial + (0,) * (length - initial)
                assert word[:initial] == (0,) * initial


def delete_rightmost_peak(x):
    """Independent literal Dyck-word deletion, rather than tail arithmetic."""
    word = ''.join('U' * a + 'D' for a in x)
    peak = word.rindex('U')
    assert word[peak + 1] == 'D'
    word = word[:peak] + word[peak + 2:]
    result, a = [], 0
    for symbol in word:
        if symbol == 'U':
            a += 1
        else:
            result.append(a)
            a = 0
    assert a == 0
    return tuple(result)


@lru_cache
def admissible_lassos():
    # Exhaustive small closed caps and all cyclic rotations at periods 1,2,4.
    cycles = {x[i:] + x[:i] for p in (1, 2, 4) for x in states(p) for i in range(p)}
    examples = set()
    for n in range(1, 7):
        for cap in states(n):
            for cycle in cycles:
                depth = Lasso((), cycle).cycle_depth
                if depth >= n or (depth and cap[-depth:] != (0,) * depth):
                    continue
                prefix = cap[:n - depth]
                lasso = Lasso(prefix, cycle)
                if lasso.normalized() == lasso:
                    examples.add(lasso)
    return tuple(sorted(examples, key=lambda x: (x.mu, x.prefix, x.cycle)))


def test_general_cap_transition_and_stronger_shrinking_theorem():
    assert len(admissible_lassos()) > 1000
    kinds = set()
    for parent in admissible_lassos():
        step = extend(parent)
        child, v, a, w = step.child, step.common_output, step.entry_carry, step.sync_word
        assert child.mu >= parent.mu - 1
        assert parent.h == parent.cycle_depth and child.h == child.cycle_depth
        assert is_catalan(child.cap)
        assert child.rho in (parent.rho, 2 * parent.rho)
        r = parent.h - a + 1
        assert r >= 0
        assert opposite_inverse(parent.cap) == v + (1,) * a + (0,) * r
        assert child.cap == v + w + (0,) * child.h
        assert len(child.cap) - len(parent.cap) == sum(w) - a
        delta = len(child.cap) - len(parent.cap)
        initial_zeros = next(i for i, symbol in enumerate(parent.cycle) if symbol)
        assert (delta <= 0) == (step.sync_delay <= initial_zeros)
        kinds.add((delta > 0) - (delta < 0))
        if delta <= 0:
            expected = opposite_inverse(parent.cap)
            for _ in range(-delta):
                expected = delete_rightmost_peak(expected)
            assert child.cap == expected
    assert kinds == {-1, 0, 1}


def test_stream_inverse_reconstructs_the_parent_and_explains_preperiod_bound():
    for parent in admissible_lassos()[::13]:
        child = extend(parent).child
        assert any(x != 1 for x in child.cycle)

        def recovered_carry(t):
            ones = 0
            while child.at(t + ones) == 1:
                ones += 1
                assert ones <= child.mu + child.rho
            end = child.at(t + ones)
            return ones + (0 if end == 0 else end - 1)

        assert recovered_carry(0) == parent.at(0)
        for t in range(child.mu + 2 * child.rho):
            d, a_next = child.at(t), recovered_carry(t + 1)
            symbol = 0 if d == 1 else a_next + int(d >= 2)
            assert symbol == parent.at(t + 1)


@pytest.mark.parametrize('width', tuple(range(21)) + (435, 436, 451, 452))
def test_carrier_lassos_against_full_finite_state_orbits(width):
    canonical = list(canonical_lassos(width))[-1]
    direct, mu, rho = direct_carrier_lasso(width)
    assert canonical == direct
    assert (canonical.mu, canonical.rho) == (mu, rho)


def test_initial_front_and_period_onsets():
    lassos = list(canonical_lassos(1000))
    assert all(x.mu == 0 for x in lassos[:436])
    assert all(x.mu > 0 for x in lassos[436:])
    onsets = [(0, 1)] + [(m, lassos[m].rho) for m in range(1, len(lassos))
                         if lassos[m].rho != lassos[m - 1].rho]
    assert onsets == [(0, 1), (1, 2), (2, 4), (6, 8), (16, 16), (452, 32)]
    assert (lassos[436].mu, lassos[436].h) == (3, 2)
    assert (lassos[452].mu, lassos[452].h) == (17, 1)
    assert all(is_catalan(x.cap) and x.h == x.cycle_depth for x in lassos)


def test_lasso_normalization_preserves_the_infinite_stream():
    for lasso in (Lasso((1, 2, 0, 2, 0), (2, 0, 2, 0)),
                  Lasso((3, 0), (0, 3, 0)), Lasso((), (1, 1, 1))):
        normalized = lasso.normalized()
        assert normalized.normalized() == normalized
        assert all(lasso.at(t) == normalized.at(t) for t in range(50))


def test_invalid_carriers_are_rejected():
    for prefix, cycle in (((), ()), ((-1,), (1,)), ((), (2,)), ((), (True,))):
        with pytest.raises(ValueError):
            Lasso(prefix, cycle)
