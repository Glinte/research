"""Independent expansion and feasibility checks for nested repetitions."""

from itertools import product
from random import Random
from unittest import TestCase

from local_history_words import Words
from rank_power_words import Locations, PowerRelation, common_tick, parse, short_period
from rank_relation import Relation
from test_support_product import repeat


def points(loc):
    hits = {loc.start}
    for a, b in loc.axes:
        hits = {t + a * i for t in hits for i in range(b + 1)}
    return hits


def expand(terms, size):
    word = [None] * size
    for letter, loc in terms:
        for i in points(loc):
            assert word[i] is None
            word[i] = letter
    return word


def clocks(w, m):
    """Two rectangular signals with incompatible periods but disjoint ones."""
    def run(x, count):
        return repeat(w, w.letter(x), count)

    def signal(p, offset, count):
        block = w.join(run(0, offset), w.join(run(1, m), run(0, 4*m*p-offset-m)))
        return repeat(w, block, count)
    return signal(m, 0, m+1), signal(m+1, 2*m, m)


class PowerTests(TestCase):
    def test_short_period(self):
        w = Words()
        for n in range(1, 11):
            for x in product(range(2), repeat=n):
                p = next((p for p in range(1, n//2+1) if x[:-p] == x[p:]), n)
                self.assertEqual(short_period(w, w.build(x)), p)

    def test_meeting(self):
        # The first common point of the two scattered sets lies outside [2,6].
        self.assertFalse(common_tick((
            Locations(0, ((1, 1), (10, 2))),
            Locations(3, ((1, 1), (7, 2))),
            Locations(2, ((1, 4),)),
        )))
        rng = Random(2026)
        for _ in range(250):
            sets = []
            for _ in range(rng.randrange(1, 5)):
                loc = Locations(rng.randrange(6))
                for _ in range(rng.randrange(3)):
                    loc = loc.repeat(loc.last() - loc.start + rng.randrange(1, 7), 3)
                sets.append(loc)
            self.assertEqual(common_tick(sets), bool(set.intersection(*map(points, sets))))

    def test_parse_substrings(self):
        rng = Random(29)
        w = Words()

        def sample(d):
            if not d:
                return [rng.randrange(4) for _ in range(2)]
            return [x for _ in range(2) for x in sample(d-1) * rng.randrange(1, 6)]

        for d in (1, 2, 3):
            for _ in range(20):
                original = sample(d)
                i, j = sorted(rng.sample(range(len(original)+1), 2))
                x = original[i:j]
                terms = parse(w, w.build(x), d, 2)
                self.assertIsNotNone(terms)
                self.assertEqual(expand(terms, len(x)), x)

    def test_drifting_clocks(self):
        w = Words()
        x, y = clocks(w, 2**15)
        self.assertGreater(w.size[x], 2**46)

        def allowed(a, b):
            return not (a and b)

        self.assertIsNone(Relation(w, 3, allowed).arithmetic(x, y))
        scan = PowerRelation(w, 3, allowed)
        self.assertTrue(scan.certify(x, y))
        self.assertEqual((scan.parsed, scan.splits), (1, 0))
        n = w.size[y]
        self.assertFalse(scan.certify(x, w.join(w.letter(1), w.slice(y, 1, n))))
        # Move the second signal one whole m-block plus one tick.
        # Only the last one of the first pulse now overlaps.
        k = 2**15 + 1
        shifted = w.join(w.slice(y, k, w.size[y]), w.slice(y, 0, k))
        self.assertFalse(scan.certify(x, shifted))

    def test_random_relation(self):
        rng = Random(652)
        for _ in range(25):
            w = Words()
            data = [
                [rng.randrange(3) for _ in range(3)] * 30 for _ in range(3)
            ]
            data[1] = [rng.randrange(3) for _ in range(5)] * 18
            seen = set(zip(*data, strict=True))
            words = tuple(map(w.build, data))
            scan = PowerRelation(w, 2, lambda *x, valid=seen: x in valid)
            self.assertTrue(scan.certify(*words))
            seen.pop()
            self.assertFalse(scan.certify(*words))
