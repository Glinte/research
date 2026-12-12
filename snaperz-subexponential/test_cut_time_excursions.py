import unittest
from random import Random

from cut_time_anchor import EMPTY, Trace
from cut_time_excursions import DOWN, HOLD, STAY, UP, decode, letter
from mass_prefix import partial_sweep, project
from snaperz import height, states, sweep


class ExcursionTests(unittest.TestCase):
    def check_path(self, orbit, rows):
        m, n = len(rows[0]), len(orbit[0])
        driver = Trace.pack(letter(x, y) for x, y in zip(rows, rows[1:]))
        result = decode(orbit[0], m, driver)
        h = next((i-1 for i, (x, y) in enumerate(zip(orbit, rows)) if project(x, m) != y),
                 len(orbit)-1)
        self.assertEqual(list(result.trace), [n-height(y) for y in orbit[1:h+1]])
        self.assertEqual(result.join(rows[h]), orbit[h])
        self.assertEqual(result.failed, h < driver.length)

    def test_full_and_arbitrary_controls(self):
        random = Random(53477)
        for n in range(2, 8):
            for x in states(n):
                orbit = [x]
                for _ in range(3*n):
                    orbit.append(sweep(orbit[-1]))
                for m in range(1, n):
                    rows = [project(y, m) for y in orbit]
                    self.check_path(orbit, rows)
                    for i in range(random.randrange(1, n), len(rows)):
                        rows[i] = random.choice((sweep, partial_sweep))(rows[i-1])
                    self.check_path(orbit, rows)

    def test_many_suppressed_rises(self):
        # The six-cell projected loop in contact-lift-obstruction.md.
        x = (1, 1, 2, 0, 3, 0, 1, 0)
        rows = [project(x, 6)]
        y = x
        for _ in range(5):
            y = sweep(y)
            rows.append(project(y, 6))
        letters = tuple(letter(u, v) for u, v in zip(rows, rows[1:]))
        self.assertIn(HOLD, letters)
        copies = 10**400
        driver = Trace.pack(letters).repeat(copies)
        result = decode(x, 6, driver)
        self.assertFalse(result.failed)
        self.assertEqual(result.join(rows[0]), x)
        self.assertEqual(result.trace.length, 5*copies)
        self.assertEqual(result.trace.count(7), 0)

    def test_mismatch_after_closed_paths(self):
        x = (1, 1, 1)
        # Width-three root lap projected to its first two ranks.
        y = x
        word = []
        while True:
            z = sweep(y)
            word.append(letter(project(y, 2), project(z, 2)))
            if z == x:
                break
            y = z
        self.assertIn(HOLD, word)
        copies = 10**150
        i = word.index(HOLD)
        driver = Trace.pack(word).repeat(copies).then(Trace.pack(word[:i] + [UP]))
        result = decode(x, 2, driver)
        self.assertTrue(result.failed)
        self.assertEqual(result.trace.length, len(word)*copies+i)

    def test_domain(self):
        x = (2, 0)
        self.assertEqual(decode(x, 1, EMPTY).join((1,)), x)
        with self.assertRaises(ValueError):
            decode(x, 2, EMPTY)
        with self.assertRaises(ValueError):
            decode(x, 1, Trace.letter(4))
        with self.assertRaises(ValueError):
            letter((1, 1), (1, 1))
        self.assertEqual(letter((1,), (1,)), STAY)
        self.assertEqual(letter((1, 1), (2, 0)), DOWN)
