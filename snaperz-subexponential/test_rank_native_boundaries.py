"""Verify the finite causal tests and replay strips on packed laps."""

from itertools import groupby, pairwise
from random import Random
from unittest import TestCase

from rank_native_boundaries import (
    GENERAL,
    NATIVE,
    Left,
    Right,
    caps,
    certificate,
    left_code,
)
from test_rank_block_mass import lap


def current(x, j):
    return x[j-1]*(x[j] == 0) - (x[j-1] > 0)


def replay(rows, i, j, start, rule):
    pieces = left_code(rows[:-1], i, start, rule)
    left = Left(pieces, rule)
    releases = sum(current(x, h) >= rule.cap for x in rows[:-1] for h in range(i-3, i+1))
    assert len(pieces) <= 350*(releases+1)
    ends = {}
    t = 0
    for hit, group in groupby(rows[:-1], lambda x: current(x, j) == -1):
        length = len(list(group))
        if hit and (length >= rule.cap or t+length == len(rows)-1):
            ends[t] = t+length-1
        t += length
    right = Right(rows[0][j] > 0, ends, (start+j) % 2, rule)
    strip = rows[0][i:j]
    for x, y in pairwise(rows):
        incoming = left.step(strip[0] > 0)
        outgoing = right.step(strip[-1])
        assert (incoming, outgoing) == (current(x, i), current(x, j))
        flow = [incoming]+[current(strip, h) for h in range(1, len(strip))]+[outgoing]
        strip = tuple(v+flow[h]-flow[h+1] for h, v in enumerate(strip))
        assert strip == y[i:j]
    return releases, len(ends)


class BoundaryTests(TestCase):
    def test_graph(self):
        self.assertEqual(certificate(GENERAL), (162, 328, 105, 460))
        self.assertEqual(certificate(NATIVE), (504, 820, 325, 1520))

    def test_packed(self):
        rng = Random(4581)
        for rule in (GENERAL, NATIVE):
            counts = [0, 0]
            for n in range(8, 25, 1+int(rule.native)):
                rows = lap(n)
                for _ in range(200):
                    a = rng.randrange(len(rows))
                    i, j = sorted(rng.sample(range(len(caps(rule)), n), 2))
                    window = [rows[(a+t) % len(rows)] for t in range(rng.randint(1, 2*n)+1)]
                    for h, c in enumerate(replay(window, i, j, a, rule)):
                        counts[h] += c
            self.assertTrue(all(counts))
