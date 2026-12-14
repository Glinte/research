"""Audit the two-collision decoder on closed inverse orbits."""

import collections
import unittest

from local_history import inverse
from snaperz import states


def orbit(x):
    first = x
    while True:
        yield x
        x = inverse(x)
        if x == first:
            return


def edge(rows, j):
    if not 0 < j < len(rows[0]):
        return (0,)*len(rows)
    return tuple(int(bool(x[j-1] and x[j])) for x in rows)


def starts(b, c):
    """Output (h, gap, candidate) in the clock of the original orbit."""
    n = len(c)
    for h in range(n):
        if not c[h] or c[h-1]:
            continue
        r = 1
        while not c[h-r-1]:
            r += 1
        tail = 0
        while tail < r and not b[h-tail-1]:
            tail += 1
        yield h, r, 0 if tail == r else tail


def marks(a, b, c):
    """One extra bit only on long eligible gaps."""
    out = [0]*len(c)
    for h, _, length in starts(b, c):
        if length >= 6:
            out[h] = a[h-2]
    return out


def decode(b, c, extra, initial):
    """Read from the two edges and the extra bit. No run lengths supplied."""
    if not any(c):
        return [initial]*len(c)
    out = list(c)
    for h, _, length in starts(b, c):
        if length not in (2, 4) and not extra[h]:
            for i in range(h-length, h):
                out[i] = 1
    return out


def run_data(b, c):
    """At each end of a B run keep its length and the preceding C string."""
    records = []
    for end, hit in enumerate(b):
        if hit and not b[(end+1) % len(b)]:
            start = end
            while b[start-1]:
                start -= 1
            r = 1
            while not b[start-r-1]:
                r += 1
            v = tuple(c[t] for t in range(start-r, start))
            records.append((end, end-start+1, v))
    return records


def seed(records):
    """Use only the two masks to predict terminal transfer bits."""
    votes = []
    for i, (_, length, v) in enumerate(records):
        _, width, w = records[(i+1) % len(records)]
        q = w+(int(width > 1),)
        if not any(q):
            votes.append(0)
            continue
        d = q.index(1)
        k = len(w)-d
        if d < 6:
            votes.append(d % 2)
        elif 1 <= k <= 4:
            votes.append(k % 2)
        elif any(v):
            votes.append(v[-1])
        elif len(v) in (2, 4):
            votes.append(0)
        elif len(v) == 1:
            votes.append(int(records[i-1][1] > 1))
        else:
            votes.append(None)
    return votes


def blocks(records):
    """The transfer bits in each returned slice are nonincreasing."""
    left = 0
    for i, (_, b, v) in enumerate(records):
        if i and (b == 1 or any(v)):
            yield left, i
            left = i
    yield left, len(records)


def open_intervals(records):
    votes = seed(records)
    for left, right in blocks(records):
        while left < right and votes[left] == 1:
            left += 1
        lo = max((i+1 for i in range(left, right) if votes[i] == 1),
                 default=left)
        hi = min((i for i in range(left, right) if votes[i] == 0),
                 default=right)
        if lo > hi:
            raise AssertionError('inconsistent seeds')
        yield lo, hi


def check_transfers(rows, j, b, c, extra, result):
    records = run_data(b, c)
    eta = [int(rows[end][j-1] > 1) for end, _, _ in records]
    t = [v[-1] if any(v) else int(length == 1) for _, length, v in records]
    e = [len(v)+1-v.index(1) if any(v) else int(length > 1)
         for _, length, v in records]
    counts = []
    active = []
    for i, bit in enumerate(eta):
        _, width, v = records[i]
        q = v+(int(width > 1),)
        cnt = sum(x and not y for x, y in zip(q, (0,)+q))
        gains = sum(x and not y for x, y in zip(v, (0,)+v))
        if cnt+t[i] != gains+1:
            raise AssertionError('run count mismatch')
        counts.append(cnt)
        if cnt:
            active.extend([eta[i-1]]+[0]*(cnt-1))
        elif eta[i-1]:
            raise AssertionError('unmatched transfer')
        if bit-eta[i-1] != t[i]-t[-1-i]:
            raise AssertionError((j, i, bit, t[i], t[-1-i]))
        if e[i]-e[-1-i] != eta[i-1]-bit:
            raise AssertionError('reflected lengths disagree')
    if active != [int(rows[h-1][j] > 0) for h, _, _ in starts(b, c)]:
        raise AssertionError('activation word mismatch')
    for i, count in enumerate(counts):
        if count-counts[-1-i] != eta[i-1]-eta[i]:
            raise AssertionError('reflected run counts disagree')
    for i, expected in enumerate(seed(records)):
        if expected is not None and eta[i] != expected:
            raise AssertionError((j, i, eta[i], expected))
    out = [None]*len(records)
    for (left, right), (lo, hi) in zip(blocks(records), open_intervals(records),
                                      strict=True):
        # The only extra advice is the first unresolved zero, if present.
        mark = next((i for i in range(lo, hi) if not eta[i]), hi)
        result['unresolved'] += hi-lo
        result['open blocks'] += int(hi > lo)
        result['corrections'] += int(mark < hi)
        out[left:right] = [1]*(mark-left)+[0]*(right-mark)
    if out != eta:
        raise AssertionError('failed reconstruction')
    decoded = [0]*len(b)
    for i, (end, _, _) in enumerate(records):
        _, width, w = records[(i+1) % len(records)]
        q = w+(int(width > 1),)
        if any(q) and (d := q.index(1)) >= 6:
            decoded[(end+d+1) % len(b)] = 1-out[i]
    if decoded != extra:
        raise AssertionError('failed mark recovery')


def check(rows, result=None):
    n = len(rows[0])
    a = b = edge(rows, 0)
    for j in range(1, n):
        c = edge(rows, j)
        extra = marks(a, b, c)
        if result is not None and j > 1:
            check_transfers(rows, j, b, c, extra, result)
        s = [int(bool(x[j])) for x in rows]
        if decode(b, c, extra, s[0]) != s:
            raise AssertionError((rows[0], j))
        for h, r, d in starts(b, c):
            length = 0
            while length < r and s[h-length-1]:
                length += 1
            if (r > 1 and not b[h-r]) or length not in (0, d):
                raise AssertionError((rows[0], j, h, r, d, length))
            if length in (2, 4) or (r > 1 and not length and d in (0, 1, 3, 5)):
                raise AssertionError((rows[0], j, h, r, d, length))
            if d >= 6 and a[h-2] != (not length):
                raise AssertionError((rows[0], j, h, r, d, length))
            if result is not None:
                result['starts'] += 1
                result['eligible'] += int(d >= 6)
                result['marked'] += extra[h]
                if d >= 6:
                    # An equivalent decision by the preceding site's zero parity.
                    t = h-d-1
                    z = 0
                    while not rows[t+1+z][j-1]:
                        z += 1
                    if z != d-extra[h]:
                        raise AssertionError((rows[0], j, h, r, d, length, z))
        a, b = b, c


class GainTests(unittest.TestCase):
    def test_all_orbits(self):
        for n in range(2, 10):
            seen = set()
            for row in states(n):
                if row not in seen:
                    rows = list(orbit(row))
                    check(rows)
                    seen.update(rows)

    def test_threshold(self):
        rows = list(orbit((29,)+(0,)*28))
        a, b, c, d = [edge(rows, j) for j in (22, 23, 24, 25)]
        for h, value in [(1839, 0), (2761, 1)]:
            self.assertIn((h, 7, 6), starts(b, c))
            self.assertEqual(b[h-8:h+2], (1, 1, 0, 0, 0, 0, 0, 0, 1, 1))
            self.assertEqual(c[h-8:h+1], (1, 0, 0, 0, 0, 0, 0, 0, 1))
            self.assertFalse(any(d[h-8:h+1]))
            self.assertEqual(a[h-2], value)
            self.assertEqual(sum(bool(x[24]) for x in rows[h-7:h]), 6*(1-value))

    def test_packed(self):
        for n in range(2, 30):
            result = collections.Counter()
            check(list(orbit((n,)+(0,)*(n-1))), result)
            if n in (21, 25, 29):
                print(n, dict(result))


if __name__ == '__main__':
    unittest.main()
