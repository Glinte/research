"""The edge correspondence, transfer blocks and saturation formula."""

import unittest

from carry_return_openings import injected, length, retime, run, scan, transfers
from carry_return_values import openings
from snaperz import states, sweep


class OpeningTests(unittest.TestCase):
    def test_transfers(self):
        for n in range(2, 9):
            for x in states(n):
                a = retime(x)
                self.assertEqual(retime(scan(x)), sweep(a))
                rows = [x]
                for _ in range(n-1):
                    rows.append(scan(rows[-1]))
                for i in range(1, n):
                    expected = transfers(a, sweep(a), i)
                    actual = []
                    for h in range(n-i):
                        actual.extend(e for e in transfers(rows[h], rows[h+1], i)
                                      if e[0] == h)
                    self.assertEqual(sorted(expected), actual)
                    # Check the labels independently of the threshold decoder.
                    left = openings(x)
                    right = openings(rows[1])
                    changes = [(j if b < i else -j)
                               for j, (b, c) in enumerate(zip(right, left), 1)
                               if (b < i) != (c < i)]
                    self.assertEqual(sorted(y for _, y in transfers(x, rows[1], i)),
                                     sorted(changes))

    def test_blocks(self):
        for n in range(2, 9):
            for x in states(n):
                y = scan(x)
                for i in range(1, n):
                    if sum(y[:i]) <= sum(x[:i]):
                        continue
                    labels, z = run(x, i)
                    self.assertEqual(len(labels), length(x[i:]))
                    v = x
                    for b in labels:
                        w = scan(v)
                        self.assertEqual(transfers(v, w, i), [(sum(v[:i])-i, b)])
                        v = w
                    self.assertEqual(v, z)
                    self.assertLessEqual(sum(scan(v)[:i]), sum(v[:i]))
                    if i == x[0] == 1:
                        sites = openings(retime(x[1:]))
                        self.assertEqual(labels, [j+2 for j in reversed(range(n-1))
                                                  if not sites[j]])

    def test_injection(self):
        checked = 0
        for n in range(1, 8):
            for row in states(n):
                for c in (1, 5):
                    try:
                        y = injected(row, c, 50)
                    except ValueError:
                        continue
                    x = row+(c,)
                    for _ in range(50):
                        x = scan(x)
                        x = x[:-1]+(x[-1]+1,)
                    self.assertEqual(y, x)
                    checked += 1
        self.assertGreater(checked, 500)


if __name__ == "__main__":
    unittest.main()
