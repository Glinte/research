"""One-sided driven suffix with two independent inputs to the seventh mask."""

from itertools import accumulate, pairwise, product
from unittest import TestCase

from arithmetic_return_family import inverse_sweep

WIDTH = 14
LENGTH = 136
TO_SEED = "e78789a9a34443456122"
X = "2123456781"
Y = "21234567878781"
SECOND = (
    "2123456785666666666661234566656781222222",
    "2123456785666123456666666666656781222222",
)
FROM_SEED = "222221234441222123444444412221234122222123456789abcd"


def replay(before):
    """Use only the incoming mass word. Local cuts 1 to 14 include the end."""
    piles = (0,) * (WIDTH - 1)
    cuts = []
    for t, mass in enumerate(before):
        cuts.append(tuple(accumulate(piles, initial=mass)))
        flow = mass - before[(t + 1) % len(before)]
        after = inverse_sweep(piles)
        piles = (after[0] + flow,) + after[1:]
    assert not any(piles)
    return list(zip(*cuts, strict=True))


def reflect(word):
    return tuple(
        sum(word[(h - WIDTH - t) % len(word)] >= h for h in range(1, WIDTH + 1))
        for t in range(len(word))
    )


def pieces():
    words = {}
    for a, b in product(range(2), repeat=2):
        digits = TO_SEED + (X + Y, Y + X)[a] + SECOND[b] + FROM_SEED
        incoming = tuple(int(d, 16) for d in digits)
        words[0, a, b] = replay(incoming)
        words[1, a, b] = replay(reflect(incoming))
    return words


def signals(left, right):
    """Recover collisions and charges directly from a physical pile history."""
    mask = [v < w for v, w in zip(left, left[1:] + left[:1], strict=True)]
    count = 0
    mass = [0] * len(left)
    for t in reversed(range(len(left))):
        count = count + mask[t] if right[t] > left[t] else 0
        assert bool(count) == (right[t] > left[t])
        mass[t] = left[t] + count
    charges = [v - u for u, v in zip(mass, mass[1:] + mass[:1], strict=True)]
    return mask, charges


class ChargeStripTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.words = pieces()

    def test_driven_suffix(self):
        for cuts in self.words.values():
            self.assertEqual(len(cuts[0]), LENGTH)
            for i, word in enumerate(cuts, 1):
                self.assertEqual(word[0], WIDTH)
                self.assertEqual(min(word), i)
            rows = list(zip(*cuts, strict=True))
            boundary = cuts[0]
            self.assertEqual(boundary[-1], WIDTH - 1)
            for t, row in enumerate(rows):
                after = rows[(t + 1) % LENGTH]
                flow = row[0] - after[0]
                donor = (
                    flow + 1 if flow > 0 else int(flow < 0 or boundary[t - 1] < row[0])
                )
                middle = 1 if t % 2 else donor % 2
                head = row[0] + 2 - middle - donor
                piles = tuple(v - u for u, v in pairwise(row))
                physical = (head, middle, donor) + piles
                self.assertGreaterEqual(min(physical), 0)
                self.assertEqual(sum(physical), WIDTH + 2)
                for j, mass in enumerate(accumulate(physical), 1):
                    self.assertGreaterEqual(mass, j)
                if t % 2 == 0:
                    self.assertEqual(head % 2, 0)
                    self.assertEqual(physical[-1], 0)
                for i in range(1 - t % 2, WIDTH + 1, 2):
                    a, b = physical[i : i + 2]
                    self.assertTrue(a == 0 and b % 2 == 0 or a % 2 == b % 2 == 1)
                self.assertEqual(
                    inverse_sweep(physical)[3:],
                    tuple(v - u for u, v in pairwise(after)),
                )

    def test_rank_reflection(self):
        for (orientation, a, b), cuts in self.words.items():
            partner = self.words[1 - orientation, a, b]
            for i, word in enumerate(cuts):
                for h in range(1, WIDTH + 1):
                    for t, mass in enumerate(word):
                        target = h - WIDTH - t
                        self.assertEqual(mass >= h, partner[i][target % LENGTH] >= h)
                        if not -LENGTH <= target < 0:
                            for other in self.words.values():
                                self.assertEqual(
                                    mass >= h, other[i][target % LENGTH] >= h
                                )

    def test_separate_charges(self):
        for (orientation, a, b), cuts in self.words.items():
            for i in range(WIDTH - 1):
                mask, charge = signals(cuts[i], cuts[i + 1])
                reference = self.words[
                    orientation, a if i == 0 else 0, b if i in (1, 2) else 0
                ]
                self.assertEqual(charge, signals(reference[i], reference[i + 1])[1])
                if orientation == 0:
                    if i == 0:
                        self.assertEqual(charge[28], -6 * (1 - a))
                    elif i == 1:
                        self.assertEqual(charge[61], -2 * b)
                    elif i == 6:
                        self.assertEqual((mask[37], mask[65]), (1 - a, b))
                        self.assertEqual((cuts[i][37], cuts[i][65]), (13 + a, 14 - b))

    def test_each_of_the_first_seven_masks(self):
        for i in range(7):
            readings = {
                tuple(signals(cuts[i], cuts[i + 1])[0])
                for (orientation, _, _), cuts in self.words.items()
                if not orientation
            }
            self.assertEqual(len(readings), 4)

    def test_isolated_scalar_readings(self):
        for (orientation, a, b), cuts in self.words.items():
            if orientation:
                continue
            charges = [signals(cuts[i], cuts[i + 1])[1] for i in range(3)]
            self.assertEqual(
                [[u[t] for u in charges] for t in (28, 60, 61)],
                [[-6 * (1 - a), 0, 0], [0, 0, -4 * (1 - b)], [0, -2 * b, 0]],
            )
