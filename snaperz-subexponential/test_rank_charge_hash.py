"""Finite checks for the one-bit sliding window bound."""

from collections import Counter
from itertools import product

import pytest


def factors(word, k):
    source = word * (k // len(word) + 2)
    return [source[i : i + k] for i in range(len(word))]


def short(word, h):
    return any(word[p:] == word[:-p] for p in range(1, h + 1))


def visible_pairs(word, h):
    # At a mismatch a,b the proof takes j between 3H and 6H.
    # Return constraints on the bits, independent of the chosen hash.
    windows = factors(word, 9 * h)
    blocks = factors(windows, 3 * h + 1)
    observed = [blocks[(a - 6 * h) % len(word)] for a in range(len(word))]
    return [
        (u, v)
        for i, u in enumerate(observed)
        for j, v in enumerate(observed[:i])
        if word[i] != word[j] and max(len(set(u)), len(set(v))) >= h
    ]


def failure(constraints, mapping):
    return any(
        all(mapping[x] == mapping[y] for x, y in zip(u, v, strict=True))
        for u, v in constraints
    )


@pytest.mark.parametrize("h", [1, 2, 3, 4])
def test_local_periods_and_exits(h):
    for p in range(1, 9):
        for word in product(range(2), repeat=p):
            if short(word * 5, h):
                continue
            pairs = visible_pairs(word, h)
            visible = {(u[0], v[0]) for u, v in pairs}
            keys = factors(word, 9 * h)
            for k in range(1, p + 1):
                extensions = factors(word, k + 3 * h)
                exits = [x for x in extensions if not short(x, h)]
                assert {x[:k] for x in exits} == set(factors(word, k))
                for i, x in enumerate(extensions):
                    for j, y in enumerate(extensions[:i]):
                        if x == y or (short(x, h) and short(y, h)):
                            continue
                        # An observable mismatch somewhere inside the pair.
                        assert any(
                            (keys[(i + d - 6 * h) % p], keys[(j + d - 6 * h) % p])
                            in visible
                            or (keys[(j + d - 6 * h) % p], keys[(i + d - 6 * h) % p])
                            in visible
                            for d in range(len(x))
                            if x[d] != y[d]
                        )


def test_all_binary_assignments_to_distinct_windows():
    # Exhaust every assignment, including hashes with collisions on most
    # windows. Check the deterministic implication for all relevant lengths.
    for h in (1, 2, 3):
        for p in range(1, 7):
            for word in product(range(2), repeat=p):
                windows = factors(word, 9 * h)
                unique = list(dict.fromkeys(windows))
                pairs = visible_pairs(word, h)
                lengths = [
                    [x for x in factors(word, k) if not short(x, h)]
                    for k in range(1, p + 1)
                ]
                counts = Counter()
                for bits in product(range(2), repeat=len(unique)):
                    mapping = dict(zip(unique, bits, strict=True))
                    bad = failure(pairs, mapping)
                    counts[bad] += 1
                    if bad:
                        continue
                    binary = tuple(mapping[w] for w in windows)
                    for k, xs in enumerate(lengths, 1):
                        observations = factors(binary, k + 6 * h)
                        sources = factors(word, k)
                        recovered = {}
                        for i, x in enumerate(sources):
                            if x in xs:
                                key = observations[(i - 6 * h) % p]
                                assert recovered.setdefault(key, x) == x
                assert counts[True] / counts.total() <= p**2 * 2 ** (-h / 2)


def test_one_collision_probability():
    # Use longer periods so the 2^(-H/2) bound has some force.
    for h in (4, 6, 8):
        word = (0,) * (h - 1) + (1,)
        windows = factors(word, 9 * h)
        one_pair = visible_pairs(word, h)[:1]
        assert one_pair
        failures = sum(
            failure(one_pair, dict(zip(windows, bits, strict=True)))
            for bits in product(range(2), repeat=h)
        )
        assert failures <= 2 ** (h / 2)


def test_exit_after_many_matching_shifts():
    word = (2,) + (0, 0, 1) * 100
    h, k = 6, 25
    prefix = word[1 : k + 1]
    matches = [
        x for x in factors(word, k + 3 * h) if x[: k + 2 * h] == word[1 : k + 2 * h + 1]
    ]
    assert len(matches) > 80
    assert short(matches[0], h)
    assert not short(matches[-1], h)
    assert matches[-1][:k] == prefix


def test_branching_with_shared_history():
    # A tag distinguishes the parents after deleting the shared prefix.
    # Children end with one and their respective siblings end with zero.
    h = 16
    tags = range(2, 10)
    k = 6 * h + 1 + 3 * h
    word = tuple(
        x
        for tag in tags
        for bit in (1, 0)
        for x in (0,) * (6 * h) + (tag,) + (0,) * (3 * h) + (bit,)
    )
    starts = list(range(0, len(word), k + 1))
    readings = factors(word, 9 * h)
    for i in starts[::2]:
        sibling = i + k + 1
        assert word[i : i + k] == word[sibling : sibling + k]
        assert not short(word[i + 6 * h : i + k + 1], h)
        for j in [sibling, *starts[::2]]:
            if i == j:
                continue
            assert word[i : i + 6 * h] == word[j : j + 6 * h]
            first = next(d for d in range(k + 1) if word[i + d] != word[j + d])
            assert first == (k if j == sibling else 6 * h)
            assert all(
                readings[i + d] == readings[j + d] for d in range(first - 9 * h + 1)
            )
            # One side already has enough distinct windows for the
            # collision argument at this mismatch, within the parent margin.
            witnesses = range(first - 6 * h, first - 3 * h + 1)
            assert len({readings[i + d] for d in witnesses}) >= h
            assert all(readings[i + d] != readings[j + d] for d in witnesses)
