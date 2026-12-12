"""Direct checks of the ternary component and the two fourteen-tick lifts."""

import unittest
from itertools import product

from arithmetic_return_family import inverse_sweep
from frontier_divider import _gate, _signal

PULSE = "--0.....2....."
IDLE = "."*14
WORDS = (
    "130200311100", "113100311100", "310200311100",
    "510400000011", "315100000011", "115111000011", "150202000011",
)


def numeric(z):
    return tuple(map(int, z))


class FourteenTest(unittest.TestCase):
    def test_ternary_component(self):
        edges = [(i, 0, (i+1) % 3) for i in range(3)]
        edges += [(i+3, 0, (i+1) % 4+3) for i in range(4)]
        edges += [(0, 1, 3), (3, 1, 6), (6, 1, 0)]
        mask = set()
        for src, bit, dest in edges:
            y = numeric(WORDS[src])
            output = ""
            for a in PULSE if bit else IDLE:
                mask.update(j for j in range(1, 11)
                            if sum(y[j:]) == len(y)-j)
                output += _signal(y)
                y = _gate(y, a)
            self.assertEqual(y, numeric(WORDS[dest]))
            expected = (PULSE if src < 3 else IDLE)[2:]+(PULSE if dest < 3 else IDLE)[:2]
            self.assertEqual(output, expected)
        self.assertEqual(mask, set(range(1, 11)))

    def test_lifts(self):
        words = ("111111", "1111150202000011", "11111502020000113010510000")
        states = list(map(numeric, words))
        start = states.copy()
        periods = (14, 42, 84)
        marks = (0, 12, 80)
        contacts = [set() for _ in words]
        for t, i in product(range(84), range(3)):
            y = states[i]
            self.assertEqual(start[i] == y, t % periods[i] == 0)
            self.assertEqual(y[:-2], states[-1][:len(y)-2])
            contacts[i].update(j for j in range(len(y)) if sum(y[:j]) == j)
            u = (t-marks[i]) % periods[i]
            self.assertEqual(_signal(y), PULSE[u] if u < 14 else ".")
            states[i] = inverse_sweep(y)
        self.assertEqual(start, states)
        self.assertEqual([len(c) for c in contacts], list(map(len, words)))
