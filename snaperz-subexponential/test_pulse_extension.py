import unittest

from functools import lru_cache

from pulse_extension import close, count, first_return, lift, section, split, step, threshold
from snaperz import reference_count


def words(m):
    if m == 1:
        yield (0,)
        return
    for x in words(m-1):
        for r in range(x[-1]+1, 3*m-2):
            yield x+(r,)


class ExtensionTests(unittest.TestCase):
    def test_child_map(self):
        for m in range(1, 6):
            slots = set()
            wanted = set()
            for x in words(m):
                y = step(x)
                self.assertEqual(threshold(y), x[-1]+3)
                for k in range(y[-1], x[-1]+1):
                    wanted.add((y, k))
                slots.add((split(x), x[-1]))
                self.assertEqual(close(close(x)), close(x))
                for r in range(x[-1]+1, 3*m+1):
                    self.assertEqual(step(x+(r,)), lift(x, r))
            self.assertEqual(slots, wanted)

    def test_exact_return(self):
        succ = lru_cache(maxsize=None)(step)
        for m in range(1, 7):
            triggers = {section(x) for x in words(m)}
            images = set()
            for s in triggers:
                y = succ(s)
                t, v = 1, int(y[-1] == 3*m)
                while y not in triggers:
                    y = succ(y)
                    t += 1
                    v += y[-1] == 3*m
                r = first_return(s[:-1])
                self.assertEqual((r.endpoint, r.steps, r.terminals), (y[:-1], t, v))
                images.add(y)
            self.assertEqual(images, triggers)

    def test_stationary_cycles(self):
        for m in range(1, 6):
            lifted = set()
            free = set()
            for x in words(m):
                y, h = step(x), x[-1]
                while y != x:
                    h = max(h, y[-1])
                    y = step(y)
                free.update(x+(r,) for r in range(h+4, 3*m+1))
                y = section(x)
                for _ in range(first_return(x).steps):
                    self.assertNotIn(y, lifted)
                    lifted.add(y)
                    y = step(y)
            self.assertFalse(lifted & free)
            self.assertEqual(lifted | free, set(words(m+1)))

    def test_root_counts(self):
        for n in range(2, 39, 2):
            if n > 2:
                self.assertEqual(step(section(tuple(range(n//2-1)))), tuple(range(n//2)))
            self.assertEqual(count(n), reference_count(n))

    def test_bad_arguments(self):
        for n in (0, 3, -2, True):
            with self.assertRaises(ValueError):
                count(n)
