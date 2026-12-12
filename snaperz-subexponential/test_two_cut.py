import unittest

from mass_prefix import project
from snaperz import states, sweep
from two_cut import TailMap, contacts, join, right_step, split


def lap(x):
    y = x
    while True:
        y = sweep(y)
        yield y
        if y == x:
            return


def literal_lift(x, m):
    u = project(x, m)
    for y in lap(x):
        u = sweep(u)
        if project(y, m) != u:
            return False
    return True


class TwoCutTests(unittest.TestCase):
    def test_domain(self):
        for x, m in [((2, 0), 2), ((1,), 1), ((0, 2), 1), ((2, 0), True)]:
            with self.assertRaises(ValueError):
                split(x, m)
        for u, y in [((2, 0), (2, 0)), ((1,), (1,)), ((0,), (1, 1))]:
            with self.assertRaises(ValueError):
                join(u, y)
        with self.assertRaises(ValueError):
            TailMap.letter(2, 2)
        with self.assertRaises(ValueError):
            TailMap.letter(2, 0).power(-1)

    def test_adjacent_cuts(self):
        for n in range(2, 10):
            for x in states(n):
                xx = sweep(x)
                for m in range(1, n):
                    parts = split(x, m)
                    self.assertEqual(parts is None, (contacts(x) >> (m-1)) & 3 == 0)
                    if parts is None:
                        continue
                    u, y = parts
                    self.assertEqual(join(u, y), x)
                    self.assertEqual(contacts(x), ((contacts(u) & ((1 << m) - 1))
                                                      | ((contacts(y) >> 1) << m)))
                    a = sweep(u)
                    z = right_step(y, a[-1])
                    if z is None:
                        self.assertIsNone(split(xx, m))
                        self.assertEqual(xx, a[:-2] + (y[0]+1, 0) + sweep(y[1:]))
                        self.assertEqual(project(xx, m), a)
                    else:
                        self.assertEqual(join(a, z), xx)

    def test_partial_products(self):
        for w in range(2, 7):
            one, zero = TailMap.letter(w, 1), TailMap.letter(w, 0)
            driver = one.power(3).then(zero.power(2)).power(8)
            for x, row in driver.table.items():
                y = x
                accepted = count = seen = 0
                for bit in (1, 1, 1, 0, 0) * 8:
                    z = right_step(y, bit)
                    if z is None:
                        break
                    accepted += 1
                    seen |= contacts(z)
                    count += z[-1]
                    y = z
                self.assertEqual((row.state, row.accepted, row.terminal, row.seen),
                                 (y, accepted, count, seen))

    def test_all_lifts_over_contacting_lower_cycles(self):
        for m in range(2, 8):
            visited = set()
            for u in states(m):
                if u in visited:
                    continue
                lower = list(lap(u))
                visited.update(lower)
                if not any(a[-1] for a in lower):
                    continue
                for w in range(2, 10-m):
                    letters = [TailMap.letter(w, i) for i in range(2)]
                    driver = letters[0].power(0)
                    for a in lower:
                        driver = driver.then(letters[a[-1]])
                    survivors = set()
                    for cycle in driver.cycles():
                        survivors.update(cycle)
                        x = join(u, cycle[0])
                        actual = list(lap(x))
                        self.assertEqual(len(actual), len(lower)*len(cycle))
                        self.assertEqual(sum(a[-1] for a in actual),
                                         sum(driver.table[y].terminal for y in cycle))
                    candidates = (y for y in states(w) if u[-1] or y[0] == 1)
                    self.assertEqual(survivors, {y for y in candidates
                                                if literal_lift(join(u, y), m)})

    def test_not_successive_single_lifts(self):
        x = (1, 1, 1, 1, 2, 1, 0, 1, 1, 1)
        self.assertTrue(literal_lift(x, 8))
        self.assertFalse(literal_lift(x, 9))
        lower = list(lap(x[:8]))
        self.assertEqual((len(lower), sum(a[-1] for a in lower)), (14, 13))
        self.assertEqual(len(list(lap(x))), 14)

    def test_large_repetition(self):
        # The lower width-three cycle has terminal word 11000 at this phase.
        one, zero = TailMap.letter(2, 1), TailMap.letter(2, 0)
        q = 10**100
        program = one.power(2).then(zero.power(3)).power(q)
        row = program.table[1, 1]
        self.assertEqual((row.state, row.accepted, row.terminal, row.seen),
                         ((1, 1), 5*q, 4*q, 7))
        self.assertEqual(list(program.cycles()), [((1, 1),)])
