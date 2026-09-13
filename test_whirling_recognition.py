from itertools import product

import pytest

from snaperz import states, sweep
from whirling_recognition import (
    area, bottom_swap, cumulative, endpoints, families, local_gate,
    noncrossing_rg, ordinary_gate, ordinary_sweep, recognition_audit, whirl_tables,
)


@pytest.mark.parametrize('n', range(1, 7))
def test_tables_match_literal_modular_whirling(n):
    # Independent implementation of the paper's repeated-increment definition.
    for words in families(n).values():
        domain = set(words)
        modulus = 1 + max(map(max, words))
        for i, tables in enumerate(whirl_tables(words)):
            for direction, delta in enumerate((1, -1)):
                for word in words:
                    candidate = list(word)
                    for _ in range(modulus):
                        candidate[i] = (candidate[i] + delta) % modulus
                        if tuple(candidate) in domain:
                            break
                    else:
                        pytest.fail('failed to return to a legal coordinate value')
                    assert tables[direction][word] == tuple(candidate)


@pytest.mark.parametrize('n', range(1, 5))
def test_encodings_against_their_intrinsic_constraints(n):
    encoded = families(n)
    expected_cumulative = {
        (0,) + middle + (n,)
        for middle in product(range(n + 1), repeat=n - 1)
        if all(v >= i for i, v in enumerate(middle, 1))
        and all(a <= b for a, b in zip(middle, middle[1:]))
    }
    expected_area = {
        (0,) + tail for tail in product(range(n), repeat=n - 1)
        if all(b <= a + 1 for a, b in zip((0,) + tail, tail))
    }
    expected_endpoints = {
        (n,) + middle + (n,)
        for middle in product(range(n + 1), repeat=n - 1)
        if all(v >= i for i, v in enumerate(middle, 1))
        and all(((n,) + middle + (n,))[j] <= end
                for i, end in enumerate((n,) + middle + (n,))
                for j in range(i + 1, end + 1))
    }
    assert set(encoded['cumulative']) == expected_cumulative
    assert set(encoded['area']) == expected_area
    assert set(encoded['subtree_endpoints']) == expected_endpoints


def test_named_examples_and_noncrossing_filter():
    assert cumulative((2, 0, 1)) == (0, 2, 2, 3)
    assert area((2, 0, 1)) == (0, 1, 0)
    assert endpoints((2, 0, 1)) == (3, 1, 3, 3)
    assert set(noncrossing_rg(3)) == {
        (1, 1, 1), (1, 1, 2), (1, 2, 1), (1, 2, 2), (1, 2, 3)}
    words = set(noncrossing_rg(4))
    assert (1, 2, 1, 2) not in words
    assert (1, 2, 2, 1) in words


@pytest.mark.parametrize('n', range(2, 9))
def test_guarded_swap_against_reference_sweep_and_fibre_whirls(n):
    xs = tuple(states(n))
    tables = whirl_tables(tuple(map(cumulative, xs)))
    for x in xs:
        current = x
        for i in range(n - 1):
            assert bottom_swap(bottom_swap(x, i), i) == x
            assert cumulative(ordinary_gate(x, i)) == tables[i + 1][1][cumulative(x)]
            assert local_gate(x, i) == ordinary_gate(bottom_swap(x, i), i)
            current = local_gate(current, i)
        assert current == sweep(x)


def test_all_n3_orders_and_directions_are_excluded():
    audit = recognition_audit()
    assert audit['snaperz_cycles'] == [(5, 1)]
    for candidate in audit['candidates'].values():
        assert candidate['schedules'] == 8
        assert candidate['matches'] == []
        assert candidate['profiles'] == [dict(cycles=((2, 1), (3, 1)), schedules=8)]


def test_n3_cycle_joining_identity_and_no_fixed_local_power():
    root, extended = (3, 0, 0), (1, 1, 1)
    for x in states(3):
        swapped = extended if x == root else root if x == extended else x
        assert sweep(x) == ordinary_sweep(swapped)
    # W_1 has order two, so these cover every fixed power.
    for exponent in range(2):
        assert any(local_gate(x, 1) != (x if exponent == 0 else ordinary_gate(x, 1))
                   for x in states(3))


@pytest.mark.parametrize('name,coordinates,labels', [
    ('cumulative', (1, 2), ('0333', '0133', '0233', '0223', '0123')),
    ('area', (2, 1), ('012', '010', '011', '001', '000')),
    ('subtree_endpoints', (1, 2), ('3223', '3323', '3123', '3133', '3333')),
    ('noncrossing_rg', (2, 1), ('123', '121', '122', '112', '111')),
])
def test_explicit_five_state_certificate(name, coordinates, labels):
    words = tuple(tuple(map(int, label)) for label in labels)
    assert set(words) == set(families(3)[name])
    tables = whirl_tables(words)
    for coordinate, permutation in zip(coordinates, ((1, 2, 0, 4, 3), (0, 4, 3, 2, 1))):
        assert all(tables[coordinate][0][word] == words[permutation[i]]
                   for i, word in enumerate(words))
