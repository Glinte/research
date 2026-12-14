"""Check the two reflected differences on inverse packed laps."""

from collections import Counter
import unittest

from local_history import inverse


def lap(n):
    rows = []
    x = (n,)+(0,)*(n-1)
    while True:
        rows.append(x)
        x = inverse(x)
        if x == rows[0]:
            return rows


def records(rows, j):
    p = len(rows)
    b = [bool(x[j-1] and x[j]) for x in rows]
    c = [bool(x[j] and j+1 < len(x) and x[j+1]) for x in rows]
    ends = [i for i in range(p) if b[i] and not b[(i+1) % p]]
    for i, stop in enumerate(ends):
        h = stop
        while b[h-1]:
            h -= 1
        t = ends[i-1]+1-(0 if i else p)
        # Read f and e using only the two masks.
        first = next((r for r in range(t, h+1) if c[r]), h+1)
        e = h-first+1
        f = h-t-e
        # Independently locate the actual start of the positive run.
        u = next(r for r in range(t, h+1) if rows[r][j])
        a = h-u
        isolated = a if first > h else 0
        transfer = int(rows[t][j+1] > 0) if j+1 < len(rows[t]) else 0
        assert transfer == (rows[t-1][j] > 1)
        flag = int(stop > h and a <= 1 and not any(c[r] for r in range(u, h)))
        yield f, e, isolated-transfer, a, flag


def decode(w):
    # All arguments depend only on the two masks and the extra scalar.
    def forward(i):
        return w[i][0], w[i][1], w[i-1][1]

    def reverse(i):
        return w[-i][0], w[~i][1], w[-i][1]

    def isolated(i):
        return max(0, w[i][2])

    def bit(i):
        return int(w[i % len(w)][2] == -1)

    for i, (f, e, x) in enumerate(w):
        differences = (isolated(i)-isolated(i-1), bit(i)-bit(i+1), bit(i-1)-bit(i))
        assert tuple(u-v for u, v in zip(forward(i), reverse(i))) == differences
        assert isolated(i) == isolated(~i)
        assert bit(i) == bit(-i)
        assert f-x > 0
        yield e+x, int(e == 1)


def check(n):
    rows = lap(n)
    out = Counter()
    for j in range(1, n):
        w = list(records(rows, j))
        assert list(decode([x[:3] for x in w])) == [x[3:] for x in w]
        out['runs'] += len(w)
        out['transfers'] += sum(x[2] == -1 for x in w)
        out['isolated'] += sum(x[2] > 0 for x in w)
        out['longest'] = max(out['longest'], max(x[2] for x in w))
    return out


class IsolatedTests(unittest.TestCase):
    def test_packed(self):
        for n in range(2, 30):
            counts = check(n)
            if n % 2 == 0:
                self.assertEqual(counts['isolated'], 0)
        self.assertEqual(counts, Counter(runs=38050, transfers=14709,
                                         isolated=1897, longest=5821))


if __name__ == '__main__':
    unittest.main()
