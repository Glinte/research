"""Audit the polynomial verifier against direct binary section moves."""

from collections import deque
from itertools import product

import pytest

from rank_section_endpoints import step
from rank_section_linear import EndpointWord, _representatives, apply


def sections(h, jump, initial):
    """Try both first sizes, allowing the queue head to end at zero."""
    found = {}
    if initial[0]:
        for first in (h, h + jump):
            q = deque(initial)
            total = 0
            word = []
            while total < 438:
                z = q.popleft()
                x = h + jump * z if word else first
                total += x
                word.append(x)
                q.append(int(x > h or total == 438))
            if total == 438:
                assert len(word) not in found
                found[len(word)] = word, tuple(q)
    return found


def test_small_delays():
    ends = set()
    for h, jump, s in product((3, 4), (1, 2), range(2, 6)):
        for q in product((0, 1), repeat=s):
            expected = sections(h, jump, q)
            for m in range(438 // (h + jump), 438 // h + 2):
                if m not in expected:
                    with pytest.raises(ValueError):
                        EndpointWord(h, jump, q, [m])
                    continue
                gaps, final = expected[m]
                ends.add(final[0])
                word = EndpointWord(h, jump, q, [m], final)
                assert word.size == m
                assert word.final == final
                assert [word.gap(i) for i in range(m)] == gaps
                if not final[0]:
                    with pytest.raises(ValueError):
                        EndpointWord(h, jump, q, [m, (0, 0)])
    assert ends == {0, 1}


def test_padded_delay():
    initial = (1,) + (0,) * 145 + (1, 0, 1)
    final = initial[146:] + (0,) * 145 + (1,)
    word = EndpointWord(3, 2, initial, [146], final)
    assert all(word.gap(k) == 3 for k in range(146))
    assert apply(word.maps[0], (*initial, 1)) == (*final, 1)
    for k in (-1, 146):
        with pytest.raises(IndexError):
            word.gap(k)
    with pytest.raises(ValueError):
        EndpointWord(3, 2, initial, [146], initial)


@pytest.mark.parametrize(
    ("h", "jump", "seed", "loop"),
    [
        (3, 1, "1001001001", "0111"),
        (4, 2, "1" * 13, "10000"),
    ],
)
def test_shared_nodes(h, jump, seed, loop):
    initial = q = tuple(map(int, seed))
    gaps = []
    rules = []
    for short in map(int, loop):
        section, q = step(q, h, jump, short)
        gaps.extend(section)
        m = len(section)
        if m not in rules:
            rules.append(m)
        leaf = rules.index(m)
        if len(gaps) == m:
            root = leaf
        else:
            rules.append((root, leaf))
            root = len(rules) - 1
    assert q == initial
    word = EndpointWord(h, jump, initial, rules, initial)
    assert [word.gap(i) for i in range(word.size)] == gaps
    for _ in range(140):
        rules.append((root, root))
        root += 1
    word = EndpointWord(h, jump, initial, rules, initial)
    assert word.size == len(gaps) << 140
    for k in (0, 2**135 + 561, word.size - 2, word.size - 1):
        assert word.gap(k) == gaps[k % len(gaps)]
    # One occurrence of the first leaf changes the queue so that the last
    # leaf is now illegal. Both leaves already have valid occurrences.
    last = rules.index(m)
    with pytest.raises(ValueError, match="section input"):
        EndpointWord(h, jump, initial, [*rules, (root, 0), (root + 1, last)])


def test_invalid_inputs():
    for q, rules in [
        ((1,), [129]),
        ((1, 2), [129]),
        ((1, 1), []),
        ((1, 1), [(0, 0)]),
        ((1, 1), [129, (-1, 0)]),
        ((1, 1), [0]),
    ]:
        with pytest.raises(ValueError):
            EndpointWord(3, 1, q, rules)


def test_quadratic_reduction():
    # On a binary cube the distinct degree <= 2 monomials form a basis.
    binary = [(*q, 1) for q in product((0, 1), repeat=5)]
    assert len(list(_representatives(binary))) == 1 + 5 + 10
    # Formal inputs prior to verification may be nonbinary. Squares matter.
    formal = [(*q, 1) for q in product((0, 1, 2), repeat=5)]
    assert len(list(_representatives(formal))) == 1 + 5 + 10 + 5
