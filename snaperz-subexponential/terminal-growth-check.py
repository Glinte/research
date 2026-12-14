"""Small exhaustive checks for terminal-growth.py."""

from pathlib import Path
import runpy
import unittest

from crossing_duality import retiming_word
from snaperz import reference_count, states, sweep

code = runpy.run_path(str(Path(__file__).with_name('terminal-growth.py')))
CounterAtRank = code['CounterAtRank']
split = code['split']


def ranks(x):
    return [i for i, a in enumerate(x) for _ in range(a)]


class ContactTests(unittest.TestCase):
    def test_intervals(self):
        machine = CounterAtRank()
        examples = set()
        for n in range(2, 9):
            for x in states(n):
                y = x
                positions = ranks(x)
                for k in range(1, n):
                    y = sweep(y)
                    gap = positions[k]-positions[k-1]
                    if not gap:
                        self.assertIsNone(split(x, k))
                        row = x
                        for _ in range(n-1):
                            row = sweep(row)
                            if split(row, k) is not None:
                                break
                        self.assertIsNotNone(split(row, k))
                    if gap != 1:
                        continue
                    cut = split(x, k)
                    self.assertEqual(cut.row(), x)
                    length, end = machine.first(cut)
                    shifted = machine.power(cut.right, length-1)
                    full, expected = x, []
                    witness = y
                    for d in range(2*length-1):
                        if witness == retiming_word(x):
                            expected.append(d)
                        witness = sweep(witness)
                        if d < length:
                            z = ranks(full)
                            self.assertEqual(z[k], cut.q)
                            self.assertEqual(z[k]-z[k-1] == 1, d == 0)
                            full = sweep(full)
                    self.assertEqual(cut.resume(length, end, shifted), full)
                    matched = cut.reflected(end, shifted)
                    self.assertEqual(expected, [length-1] if matched else [])
                    examples.add((cut.threshold > 1, length > 1, matched))
        self.assertEqual(len(examples), 8)

    def test_periods(self):
        for n in range(2, 23):
            answer = reference_count(n)
            for k in range(1, n):
                self.assertEqual(CounterAtRank().packed(n, k), answer)


if __name__ == '__main__':
    unittest.main()
