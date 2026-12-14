"""Check both orientations of the one-total branch bound."""

from bisect import bisect_left
from itertools import accumulate, combinations
from unittest import TestCase

from test_rank_block_anchor import long_read
from test_rank_block_mass import lap


def read_right(seed, total, reflected):
    """Recover one right prefix word using its preceding n+1 letters in q."""
    n = len(seed) - 1
    clocks = [u + n - value for u, value in enumerate(reversed(seed))]
    right = clocks[0]
    left = right + total[0]
    entered = {
        a: bisect_left(clocks, a) - reflected[n+1-a]
        for a in range(right+1, left+1)
    }
    result = [n-right]
    for q, mass in enumerate(total[1:], 1):
        t = 1-q
        assert all(u <= t for u in entered.values())
        if mass:
            left -= sum(u == t for u in entered.values())
        else:
            left = right-1
        right = left-mass
        entered = {
            a: entered[a] if a in entered else t-reflected[n+1-a]
            for a in range(right+1, left+1)
        }
        result.append(n-q-right)
    return result


def segment(word, start, length):
    return [word[t % len(word)] for t in range(start, start+length)]


def check_readings(n, boundary, ordinary, reflected, right):
    p = len(ordinary)
    k = n+3
    for start in range(p):
        a = segment(boundary, start-n, n+1)
        u = segment(ordinary, start-n, n+k)
        v = segment(reflected, start, k+n)
        recovered_v = recovered_u = 0
        for h in range(1, n+1):
            if right:
                recovered_v += a[n-h]-u[n-h] < h <= a[n-h]
                amount = v[h]
                recovered_u += a[n] >= h and a[n-amount] < h+amount
            else:
                recovered_v += a[h] < h <= a[h]+u[h]
                amount = v[n-h]
                recovered_u += a[n] < h and a[n-amount] >= h-amount
        assert recovered_v == v[0]
        assert recovered_u == u[n]
        if right:
            found = read_right(a, u[n:], v)
        else:
            found = [l for l, _ in long_read(a, u[n:], v)]
        assert found == segment(boundary, start, k)


def check_first_break(n, boundary, ordinary, reflected):
    p = len(ordinary)
    joint = list(zip(boundary, ordinary, reflected, strict=True))
    tested = 0
    for x, y in combinations(range(p), 2):
        d = 0
        while d < p and joint[(x+d) % p] == joint[(y+d) % p]:
            d += 1
        if d < n+1 or d == p:
            continue
        i, j = (x+d) % p, (y+d) % p
        a, u = boundary[i] != boundary[j], ordinary[i] != ordinary[j]
        assert a or u
        if not (a and u):
            assert segment(reflected, i, n+1) != segment(reflected, j, n+1)
        tested += 1
    return tested


class BreakTests(TestCase):
    def test_both_endpoints(self):
        tested = [0, 0]
        for n in range(1, 14):
            rows = [tuple(accumulate(x, initial=0)) for x in lap(n)]
            p = len(rows)
            shift = 3*n+1
            c = -2*shift
            for l, r in combinations(range(n+1), 2):
                mass = [x[r]-x[l] for x in rows]
                for right in (False, True):
                    times = [-q if right else q for q in range(p)]
                    a = [rows[(t+shift) % p][r if right else l] for t in times]
                    u = [mass[(t+shift) % p] for t in times]
                    v = [mass[(c-t-n*right+shift) % p] for t in times]
                    check_readings(n, a, u, v, right)
                    tested[right] += check_first_break(n, a, u, v)
        self.assertGreater(min(tested), 100)
