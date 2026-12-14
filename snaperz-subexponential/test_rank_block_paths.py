"""Exercise clock replay with a delay at one cut."""

from itertools import accumulate
from random import Random
from unittest import TestCase

from test_rank_block_anchor import long_read
from test_rank_block_mass import lap


def check_delay(rows, left, right, delay, start, length):
    n = len(rows[0])-1
    p = len(rows)
    size = n + 2*delay

    def x(t):
        return rows[t % p][left]

    def y(t):
        return rows[(t-delay) % p][right] + 2*delay

    def mass(t):
        return y(t)-x(t)

    past = [x(t) for t in range(start-size, start+1)]
    forward = [mass(start+u) for u in range(length)]
    backward = [mass(2*delay-start-u) for u in range(length+size)]
    result = long_read(past, forward, backward)
    for u, pair in enumerate(result):
        t = start+u
        assert pair == (x(t), y(t))
        if delay:
            assert y(t+1) >= x(t)+1
        for a in pair:
            assert 0 <= a <= size


class PathTests(TestCase):
    def test_all_pairs(self):
        for n in range(1, 13):
            rows = [tuple(accumulate(x, initial=0)) for x in lap(n)]
            for left in range(n+1):
                for right in range(n+1):
                    delays = [0, 1, 3] if left < right else [n//2+1]
                    for delay in delays:
                        for start in range(len(rows)):
                            check_delay(rows, left, right, delay, start, n+1)

    def test_long_delays(self):
        rng = Random(107)
        for n in (6, 9, 14, 17, 20, 21):
            rows = [tuple(accumulate(x, initial=0)) for x in lap(n)]
            for _ in range(24):
                left, right = rng.sample(range(n+1), 2)
                delay = rng.randrange(1+len(rows), 2*len(rows)+n+1)
                check_delay(rows, left, right, delay, rng.randrange(len(rows)),
                            len(rows)+3)
