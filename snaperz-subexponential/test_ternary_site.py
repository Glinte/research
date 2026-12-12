import random
import unittest

from frontier_counter import (
    LENGTH,
    MARK,
    PRICE,
    SHAPES,
    SPACING,
    ZEROS,
    CounterCycle,
    action,
    symbols,
)
from frontier_retention import untriangle
from frontier_rotation import decode
from snaperz import sweep
from ternary_site import (
    COST,
    STEP,
    Section,
    head_visits,
    letter,
    locate,
    phase,
    section,
    site,
)


class _ShortSection(Section):
    """Use a short explicit letter queue in place of symbol encodings."""

    def entry(self, j):
        return self.circle[j]


class TestTernarySite(unittest.TestCase):
    def test_explicit_queue(self):
        for xs, shape in zip([(0, 0), (1, 0, 2), (2, 1, 0), (2, 2)], SHAPES):
            code = sum(((2+x,) + (1,)*SPACING for x in xs[:-1]), ())
            i = len(code)
            code += (0, xs[-1]) + untriangle(shape + (0,)*(14-len(shape)))
            row = (1,) + decode(code)
            rows = [row]
            for _ in range(i+PRICE+xs[0]):
                rows.append(sweep(rows[-1]))
            start = 0
            for turn in range(STEP):
                for r in range(3 if turn else 4+xs[0]):
                    s = _ShortSection(xs, 0, shape, turn, r, turn)
                    for j in (0, 1, 2, i-2, i-1, *range(STEP-turn, i, STEP)):
                        self.assertEqual(s.retimed(j, i), rows[start+r+j][j])
                    if turn in (0, 1, 2, 137, SPACING):
                        tail = tuple(s.retimed(j, i) for j in range(i, len(row)))
                        self.assertEqual(tail, rows[start+r+i][i:])
                start += 3 if turn else 4+xs[0]
            self.assertEqual(start, PRICE+xs[0])

    def test_marker_passes(self):
        n = 4
        c, data = MARK, (0,)*n
        for t in range((n+1)*3**n):
            self.assertEqual(phase(n, t), (c, data))
            c, data = action(c, data[0]), data[1:] + (c,)
        self.assertEqual((c, data), (MARK, (0,)*n))

    def test_zero_runs(self):
        for c in range(4):
            t = q = 0
            for x, zeros in zip(symbols(c), ZEROS, strict=True):
                for offset, index, expect in (
                        (0, 0, x), (PRICE+x-1, 0, x), (PRICE+x, 1, 0),
                        ((zeros+1)*PRICE+x-1, zeros, 0)):
                    done, _, delta = locate(SHAPES[MARK], c, t+offset)
                    self.assertEqual(done, q+index)
                    self.assertEqual(delta, offset-index*PRICE-(x if index else 0))
                    self.assertEqual(letter(c, done), expect)
                t += (1+zeros)*PRICE+x
                q += 1+zeros
            self.assertEqual((q, t), (LENGTH, COST))

    def test_sparse_times(self):
        rng = random.Random(310)
        for n in (1, 2, 17, 200):
            m = CounterCycle(n)
            fixed = STEP*m.slots
            end = m.count().period
            self.assertEqual(head_visits(n, -777, end), m.count().section_returns)
            self.assertEqual(head_visits(n, 0, COST), STEP*LENGTH)
            for _ in range(64):
                j = rng.choice([rng.randrange(fixed-30, fixed+14), rng.randrange(500),
                                rng.randrange(fixed+14)])
                t = rng.choice([rng.randrange(-1000, 1000), rng.randrange(end),
                                rng.randrange(-1, 5)*COST+rng.randrange(-7, 7),
                                fixed+rng.randrange(0, 1000)])
                v = site(n, t, j)
                self.assertEqual(v, site(n, t+end, j))
                lft, b, r = (site(n, t+1, k) if k >= 0 else 0 for k in (j-1, j, j+1))
                self.assertEqual(v, b + lft*(b == 0) - (lft > 0) - b*(r == 0) + (b > 0))
                self.assertEqual(site(n, t, 0) == 1, not section(n, t).remainder)
            self.assertEqual(site(n, -(1 << 4096), m.width-1), 0)
            with self.assertRaises(IndexError):
                site(n, 0, m.width)
