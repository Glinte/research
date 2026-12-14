"""Verify the marker, ladder visits and interior deletion codes on literal covers."""

from itertools import accumulate
from unittest import TestCase

from defect_front import front
from mass_kernel_carrier import language
from mass_kernel_rank_test import witnesses
from rank_release_images import Lap
from snaperz import states, sweep


def cover(x):
    """First full-rank cover, if one exists, with outputs only."""
    y = x
    missing = set(range(1, len(x)))
    rows = []
    while True:
        y = sweep(y)
        rows.append(y)
        r = positions(y)
        missing = {i for i in missing if r[i]-r[i-1] > 1}
        if not missing:
            return rows
        if y == x:
            return []


def positions(x):
    return tuple(i for i, count in enumerate(x) for _ in range(count))


def occupancies(r):
    return tuple(r.count(r[0]+j) for j in range(len(r)))


def levels(rows):
    peaks = list(map(max, zip(*(positions(x) for x in rows))))
    return [peaks.index(j)-j for j in range(peaks[-1]+1)]


def reverse_prefix(x, bits):
    """Undo an interior record with literal inverse gates."""
    a = list(x)
    for move in reversed(bits):
        if move:
            a.append(1)
        elif a[-1]:
            raise AssertionError("a stay needs a terminal zero")
        for i in range(len(a)-2, -1, -1):
            if a[i] and a[i+1]:
                a[i] += 1
                a[i+1] -= 1
            elif a[i]:
                a[i+1] = a[i]-1
                a[i] = 1
    return tuple(a)


def path(rows, d, start, j, limit):
    bits, sites, reset = [], [j], 0
    for t in range(start, min(start+limit, len(rows)-1)):
        if not j or d[j-1] != d[j]:
            break
        x, y = rows[t:t+2]
        move = int(y[j-1] > 0)
        if not move and x[j] == 1:
            reset += 1+(x[j+1] if j+1 < len(x) else 0)
        j -= move
        bits.append(move)
        sites.append(j)
        yield tuple(bits), sites, reset


class CrossingTest(TestCase):
    def check_code(self, rows, d, t, bits, sites, phase):
        """Phase is r minus e on the first output, or None off the paired sector."""
        left, right = 0, len(bits)
        if phase is not None:
            left += (phase+t+d[sites[0]]) % 2 == 0
            right -= (phase+t+right+d[sites[0]]) % 2 == 0
        if left >= right:
            return
        k = sites[right]
        word = bits[left:right]
        length = word.count(0)
        if phase is not None:
            length |= 1
        if not length or length >= k or d[k-length] != d[k]:
            return
        tail = rows[t+right][k-length:k]
        completed = (length+1-sum(tail),)+tail
        self.assertTrue(all(v >= 0 for v in accumulate(a-1 for a in completed)))
        recovered = reverse_prefix(completed, word)
        self.assertEqual(sum(recovered), len(recovered))
        if phase is None:
            self.assertIn(word[::-1], language(len(word)))
        else:
            self.assertIsNone(front(completed))
            self.assertEqual(completed[0] % 2, 0)
            self.assertEqual(word[::2], word[1::2])
            self.assertIn(word[::2][::-1], language(len(word)//2, True))
        self.checked.add((phase is not None, bool(d[k])))

    def check_rows(self, rows, phase):
        d = levels(rows)
        heights = [list(accumulate((a-1 for a in x), initial=0)) for x in rows]
        self.assertEqual(d, list(map(min, zip(*heights)))[:len(d)])
        for t, (x, height) in enumerate(zip(rows, heights)):
            for j, floor in enumerate(d):
                if height[j] != floor:
                    continue
                self.assertGreater(x[j], 0)
                self.assertEqual(min(height[j:len(d)]), floor)
                for bits, sites, reset in path(rows, d, t, j, 9):
                    h, k = len(bits), sites[-1]
                    y = rows[t+h]
                    self.assertEqual(heights[t+h][k], floor)
                    self.assertEqual(h, 2*(j-k)+x[j]-y[k]+reset)
                    if bits[-1]:
                        self.assertEqual(reverse_prefix(y[:k], bits), x[:j])
                        self.check_code(rows, d, t, bits, sites, None)
                        if phase is not None:
                            self.check_code(rows, d, t, bits, sites, phase)

    def test_marker(self):
        self.checked = set()
        for n in range(2, 10):
            for x in states(n):
                rows = cover(x)
                if rows:
                    self.check_rows(rows, x[0] % 2 if front(x) is None else None)
        for n in range(2, 19):
            lap = Lap(n)
            rows = lap.rows+[lap.rows[0]]
            for a, b, start, end in witnesses(lap):
                r = [x[a:b] for x in rows[start+1:end+1]]
                phase = (r[0][0]+start-a) % 2 if n % 2 == 0 else None
                self.check_rows([occupancies(y) for y in r], phase)
        self.assertEqual(len(self.checked), 4)

    def test_reset(self):
        rows = cover((1, 1, 1, 2, 0, 2, 1, 1, 0))
        self.assertEqual(levels(rows), [0]*9)
        bits, sites, reset = list(path(rows, levels(rows), 0, 6, 6))[-1]
        self.assertEqual((bits, sites[-1], reset), ((1, 0, 0, 0, 0, 1), 4, 4))

    def test_rates(self):
        self.assertLess(173**5, 4**2 * 100**5)
        self.assertLess(173**17 * 4**5, 27**5 * 100**17)
