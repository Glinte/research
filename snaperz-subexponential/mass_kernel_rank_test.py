from collections import Counter, defaultdict
from functools import cache
from itertools import product
from unittest import TestCase

from mass_kernel_debit import DebitWall
from defect_front import front
from mass_kernel_rank import (
    anchor_parts, charges, empty_visit, left_chains, local_peaks, peak_anchors,
    right_exits, sample_rows,
)
from rank_cover import step
from rank_release_images import Lap
from snaperz import states
from test_rank_merge import endpoints, normalize


def witnesses(lap):
    """One start per physical range and first cover endpoint."""
    n = lap.n
    latest = [0]*(n+1)
    for t, mask in enumerate(lap.masks, 1):
        prior = latest.copy()
        for i in range(1, n):
            if mask & (1 << i):
                latest[i] = t
        for l in range(n-1):
            old = new = t
            for h in range(l+2, n+1):
                old = min(old, prior[h-1])
                new = min(new, latest[h-1])
                start = max(latest[l], latest[h], old)
                if start < new:
                    yield l, h, start, t


def literal_chains(lap, b):
    result = {}
    for l in range(lap.n):
        for h in range(l+b+1, lap.n+1):
            exterior = (1 << l) | (1 << h)
            ends = [i for i, mask in enumerate(lap.masks) if mask & exterior]
            start = 0
            for end in ends+[len(lap.masks)]:
                pos = start
                rows = {}
                while pos < end:
                    when, last = max(
                        (next((i for i in range(pos, end)
                               if lap.masks[i] & (1 << c)), end), c)
                        for c in range(l+b, h))
                    if when == end:
                        break
                    rows[normalize(lap.rows[pos][l:h])] = last-l
                    pos = when+1
                if rows:
                    result[l, h, start, end] = Counter(rows.values())
                start = end+1
    return result


@cache
def sector_extension(x):
    """Try the sixteen boundary choices for an aligned even-sector word."""
    for left, first, last, right in product((0, 1), repeat=4):
        size = len(x)+left+first+last+right
        if size % 2:
            continue
        y = [0]*size
        for i in x:
            y[i+left] += 1
        y[0] += left
        y[left] += first
        y[left+x[-1]] += last
        if right:
            y[left+x[-1]+1] = 1
        if y[0] % 2 and front(tuple(y)) is None:
            return tuple(y)


class RankTest(TestCase):
    def test_pebble_traversal(self):
        def place(i, size):
            if size == 1:
                return [i]
            d = size//2
            left = place(i, d)
            return left+place(i+d, d)+left[::-1]

        for k in range(1, 4):
            m = 8**k
            first = place(0, m//2)
            for moves in (place(0, m), first+[m//2]+first[::-1]+list(range(m//2+1, m))):
                path = [0]
                for i in moves:
                    self.assertTrue(i == 0 or path[-1] & (1 << (i-1)))
                    path.append(path[-1] ^ (1 << i))
                t, indices = empty_visit(path, 0, m)
                self.assertEqual(len(indices), k+1)
                for j, i in enumerate(indices):
                    self.assertTrue(path[t] & (1 << i))
                    for other in indices[j+1:]:
                        self.assertGreater(abs(other-i), m//8**(j+1))

    def test_ramp_peaks(self):
        for k in range(1, 3):
            m = 8**k
            n = 1+(2*k+1)*m
            ramp = [tuple(min(i, max(0, i+t+1-n)) for i in range(n)) for t in range(n)]
            self.assertTrue(all(step(x) == y for x, y in zip(ramp, ramp[1:])))
            for rows in (ramp, ramp[-1:]):
                t, indices = peak_anchors(rows)
                self.assertEqual(len(indices), k+1)
                for j, i in enumerate(indices):
                    self.assertEqual(rows[t][i], i)
                    for other in indices[j+1:]:
                        self.assertGreaterEqual(abs(other-i), m//8**(j+1))

    def check_anchors(self, outputs):
        w = len(outputs[0])
        t, ribbon = peak_anchors(outputs)
        for i in ribbon:
            self.assertEqual(outputs[t][i], max(x[i] for x in outputs))
            self.assertTrue(all(outputs[t][j]-outputs[t][i] <= j-i for j in range(i, w)))
        for c in range(1, w):
            if any(row[c]-row[c-1] < 2 for row in outputs[:-1]):
                continue
            self.assertLessEqual(outputs[-1][c]-outputs[-1][c-1], 1)
            replay, parts = anchor_parts(outputs, c)
            self.assertTrue(all(x <= i for v in parts for i, x in enumerate(v)))
            self.assertGreaterEqual(sorted(map(len, parts))[1]*4, w)
            x = parts[0]
            for v in parts[1:]:
                x += tuple(x[-1]+z for z in v[1:])
            if replay:
                for _ in outputs:
                    x = step(x)
                    if x[c]-x[c-1] < 2:
                        break
                else:
                    self.fail("last cut never activated")
            self.assertEqual(x, normalize(outputs[-1]))

    def test_packed_anchors(self):
        for n in range(2, 18):
            lap = Lap(n)
            rows = lap.rows+[lap.rows[0]]
            for a, b, start, end in witnesses(lap):
                self.check_anchors([x[a:b] for x in rows[start+1:end+1]])

    def test_arbitrary_anchors(self):
        for n in range(2, 9):
            for word in states(n):
                start = tuple(i for i, count in enumerate(word) for _ in range(count))
                x, outputs = start, []
                missing = set(range(1, n))
                while True:
                    x = step(x)
                    outputs.append(x)
                    missing = {i for i in missing if x[i]-x[i-1] >= 2}
                    if not missing:
                        self.check_anchors(outputs)
                        break
                    if x == start:
                        break

    def test_sector_extensions(self):
        for n in range(2, 11, 2):
            for row in states(n):
                if front(row) is not None:
                    continue
                particles = tuple(i for i, size in enumerate(row) for _ in range(size))
                for l in range(n):
                    for r in range(l+1, n+1):
                        x = normalize(particles[l:r])
                        if all(y <= i for i, y in enumerate(x)):
                            self.assertTrue(sector_extension(x))

    def test_local_peaks(self):
        for n in range(2, 20):
            lap = Lap(n)
            rows = lap.rows+[lap.rows[0]]
            delays = (1, 4, 32)
            peaks = local_peaks(lap, delays)
            groups = {k: defaultdict(set) for k in (0, *delays)}
            for a, b, _, t in witnesses(lap):
                since = max((i+1 for i in range(t)
                             if lap.masks[i] & (1 << a)), default=0)
                groups[0][a, b, since].add(normalize(rows[t][a:b]))
            for a in range(n-2):
                for b in range(a+2, n):
                    since = start = covered = 0
                    band = (1 << b)-(1 << (a+1))
                    for i, mask in enumerate(lap.masks):
                        if mask & (1 << a):
                            since = start = i+1
                            covered = 0
                        elif mask & (1 << b):
                            if covered == band:
                                for d in delays:
                                    if i-start >= d:
                                        groups[d][a, b, since].add(normalize(rows[i][a:b]))
                            start, covered = i+1, 0
                        else:
                            covered |= mask & band
            for k, (count, *arg) in peaks.items():
                self.assertEqual(count, max(map(len, groups[k].values()), default=0))
                if count:
                    self.assertEqual(count, len(groups[k][tuple(arg)]))

    def test_left_chains(self):
        for n in range(2, 17):
            lap = Lap(n)
            for b in (1, 2, 4):
                actual = {tuple(key): value for *key, value in left_chains(lap, b)}
                self.assertEqual(actual, literal_chains(lap, b))

    def test_right_exits(self):
        for n in range(2, 20):
            lap = Lap(n)
            rows = lap.rows+[lap.rows[0]]
            cases = list(witnesses(lap))
            for delay in (1, 4, 32):
                events = right_exits(lap, delay)
                literal = {}
                for right in range(2, n):
                    start = 0
                    for end, mask in enumerate(lap.masks):
                        if not mask & (1 << right):
                            continue
                        if end-start >= delay:
                            left = right-1
                            while any(m & (1 << left) for m in lap.masks[start:end]):
                                left -= 1
                            if left+1 < right:
                                key = normalize(rows[end][left:right])
                                literal[key] = max(literal.get(key, 0), end-start)
                        start = end+1
                self.assertEqual(literal, {key: v-u for key, (_, _, u, v)
                                           in events.items()})
                for l, h, start, t in cases:
                    mask = 0
                    for m in lap.masks[start:t]:
                        mask |= m
                    a, b, u = l, h, t
                    while b < n:
                        if mask & (1 << b):
                            b += 1
                            continue
                        end = next(i for i in range(u, len(lap.masks))
                                   if lap.masks[i] & (1 << b))
                        if end-u >= delay:
                            break
                        while u <= end:
                            mask |= lap.masks[u]
                            u += 1
                    while mask & (1 << a):
                        a -= 1
                    self.assertLessEqual(u-t, n*delay)
                    if b == n:
                        right, shift = n, 0
                    else:
                        left = b-1
                        prior = max((i+1 for i in range(start)
                                     if lap.masks[i] & (1 << b)), default=0)
                        while any(m & (1 << left) for m in lap.masks[prior:end]):
                            left -= 1
                        key = normalize(rows[end][left:b])
                        self.assertTrue(all(v <= i for i, v in enumerate(key)))
                        _, right, since, until = events[key]
                        shift = until-end
                        self.assertLessEqual(since, start+shift)
                    offset = right-b
                    self.assertEqual(normalize(rows[u][a:b]),
                                     normalize(rows[u+shift][a+offset:right]))
                    self.assertEqual(normalize(rows[t][l:h]),
                                     normalize(rows[t+shift][l+offset:h+offset]))

    def test_charges(self):
        for n in range(2, 19):
            _, rows = endpoints(n)
            table = DebitWall()
            table.count(n)
            actual = set()
            for block, y in charges(n):
                actual.add(block.digits)
                self.assertIn(y, rows[len(y)])
            self.assertEqual(actual, {x for x, k in table.choice.items() if k is None})

    def test_every_contact_interval(self):
        for n in range(2, 20):
            table = DebitWall()
            count = table.count(n)
            factors = set()
            for row in sample_rows(n, table):
                self.assertLessEqual(sum(row), n)
                y = tuple(i for i, size in enumerate(row) for _ in range(size))
                for l in range(len(y)-1):
                    for r in range(l+2, len(y)+1):
                        factors.add(normalize(y[l:r]))
            x = (0,)*n
            contact = [0]*n
            hit = Counter()
            for tick in range(1, count.period+1):
                x = step(x)
                for k in range(1, n):
                    if x[k]-x[k-1] <= 1:
                        contact[k] = tick
                for l in range(n-1):
                    last = tick
                    for r in range(l+1, n):
                        last = min(last, contact[r])
                        if normalize(x[l:r+1]) in factors:
                            hit[l, r] = tick
                        self.assertGreaterEqual(hit[l, r], last)
