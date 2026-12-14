"""Replay the three-delay identities on both arbitrary words and packed cuts."""

from math import gcd
from random import Random
from unittest import TestCase

from local_history import inverse
from test_rank_block_mass import lap


def read(word, i, size):
    return [word[t % len(word)] for t in range(i, i+size)]


def subtract(x, y):
    return [a-b for a, b in zip(x, y, strict=True)]


def shifted(x, u):
    return read(x, u, len(x))


def integrate(dx, seed, length):
    out = list(seed)
    for i in range(length-len(seed)):
        out.append(out[i] + dx[i])
    return out[:length]


def recover(du, dv, u, v, seed, length):
    """Integrate both differences on the finite interval with a right margin."""
    values = dict(enumerate(seed))
    for j in range(len(seed)):
        i = j
        while True:
            x = values[i] + du[i]
            i += u
            if i >= v:
                i -= v
                x -= dv[i]
            if i == j:
                break
            values[i] = x
    for i in range(v, length):
        values[i] = values[i-v] + dv[i-v]
    return [values[i] for i in range(length)]


def cone(row, r, d):
    """Compute d prefix masses after discarding all distant piles."""
    n = len(row)
    mass = sum(row[:r])
    if r in (0, n):
        return [mass]*d
    x = (0,)*d + row + (0,)*d
    x = x[r:r+2*d]
    out = [mass]
    for j in range(d, 1, -1):
        mass -= x[j-1]*(not x[j]) - (x[j-1] > 0)
        out.append(mass)
        x = inverse(x)[1:-1]
    return out


class GridTests(TestCase):
    def check_grid(self, left, right, delays, start, k):
        a, b, c = delays
        h = max(abs(a), abs(c))
        u, v = b-a, c-a
        d = gcd(u, v)
        aa, ab, ac = [subtract(shifted(right, j), left) for j in delays]
        # Three separate differences satisfy the addition.
        x = subtract(shifted(ac, b), shifted(ac, a))
        y = subtract(shifted(aa, c), shifted(aa, b))
        z = subtract(shifted(ab, c), shifted(ab, a))
        self.assertEqual(subtract(z, y), x)
        for word, dx, shift, gap in ((ac, x, a, u), (aa, y, b, v-u), (ab, z, a, v)):
            seed = read(word, start, gap)
            rebuilt = integrate(read(dx, start-shift, k), seed, k)
            self.assertEqual(rebuilt, read(word, start, k))

        # Invert the two shifts from just d prefix letters.
        origin, size = start-2*h, k+4*h
        first, second, third = [read(w, origin, size+2*v) for w in (aa, ab, ac)]
        du, dv = subtract(second, first), subtract(third, first)
        seed = read(right, origin+a, d)
        out = recover(du, dv, u, v, seed, size)
        self.assertEqual(out, read(right, origin+a, size))
        self.assertEqual(subtract(out, first[:size]), read(left, origin, size))
        # Same residue class needs no seed.
        unknown = recover(du, dv, u, v, [0]*d, size)
        for j in range(-h, h+1):
            if (j-a) % d:
                continue
            got = [first[t] + unknown[t+j-a] - unknown[t] for t in range(2*h, 2*h+k)]
            self.assertEqual(got, subtract(read(right, start+j, k), read(left, start, k)))

        # With one prefix, recover from two offsets only.
        dx = subtract(ab, shifted(aa, u))
        self.assertEqual(dx, subtract(shifted(left, u), left))
        self.assertEqual(integrate(read(dx, start, k), read(left, start, u), k),
                         read(left, start, k))

    def test_arbitrary(self):
        rng = Random(8391)
        for _ in range(240):
            p = rng.randint(1, 80)
            x, y = [[rng.randrange(100) for _ in range(p)] for _ in range(2)]
            delays = sorted(rng.sample(range(-24, 25), 3))
            self.check_grid(x, y, delays, rng.randrange(p), rng.randint(1, 120))

    def test_packed(self):
        for n in range(2, 15):
            rows = lap(n)
            prefixes = [[sum(x[:r]) for x in rows] for r in range(n+1)]
            for cut in range(n+1):
                for t, row in enumerate(rows):
                    self.assertEqual(cone(row, cut, 5), read(prefixes[cut], t, 5))
                other = (cut+n//2) % (n+1)
                for delays in [(-9, -5, 1), (-2, 0, 3), (3, 12, 27)]:
                    self.check_grid(prefixes[cut], prefixes[other], delays,
                                    len(rows)-2, len(rows)+1)
