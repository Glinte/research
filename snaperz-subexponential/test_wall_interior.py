import unittest
from itertools import combinations_with_replacement, product

from peak_gap_code import decode, encode
from prefix_carrier import right_code
from snaperz import sweep
from wall_interior import (Count, children, delay, delay_terms, head_blocks,
                           jump, length, locate, parent, positive_jump,
                           scattering, schedules, turn)
from wall_stacks import Stacks


def physical_end(mass, address):
    bits = (1,)+tuple(bit for v in address for bit in (0,)*v+(1,))
    x = decode(bits)
    return x+(mass-sum(x),)


class InteriorTest(unittest.TestCase):
    def test_lower_pulls_and_countdowns(self):
        wall = Stacks()
        tail = (2, 0, 3, 0)
        for n in range(1, 5):
            for name in product(range(3), repeat=n):
                birth, _ = wall.birth(name)
                for mass in (birth, birth+2):
                    start = physical_end(mass, name)+tail
                    z = start
                    pending = iter(children(wall, mass, name))
                    shifted = length(name)
                    for t in range(1, 100000):
                        z = sweep(z)
                        if z[n+1] and sweep(z[:n+1])[-1] == 1:
                            break
                        if z[n] and sweep(z[:n])[-1] == 1:
                            offset, r, x = next(pending)
                            self.assertEqual(t, offset)
                            self.assertEqual(parent(wall, r, x, mass), (t, name))
                            self.assertEqual(z[:n+1], physical_end(r, x))
                            self.assertEqual(shifted, t+length(x))
                            shifted += delay(wall, r, x)
                            u = mass-r
                            suffix = tail
                            for _ in range(t-u-1):
                                suffix = sweep(suffix)
                            self.assertEqual(right_code(z[n+1:]),
                                             (0,)*u+(1,)+right_code(suffix))
                    else:
                        self.fail("no upper return in the test window")
                    self.assertIsNone(next(pending, None))
                    self.assertEqual(shifted, length(name)+delay(wall, mass, name))
                    z = start
                    for _ in range(length(name)):
                        z = sweep(z)
                    for size in head_blocks(wall, mass, name):
                        for head in range(size, 0, -1):
                            self.assertEqual(z[0], head)
                            z = sweep(z)

    def test_packed_schedules(self):
        wall = Stacks()
        for n in range(2, 10):
            root = (n,)+(0,)*(n-1)
            actual = set()
            x = root
            while True:
                if x[0] == 1 and x[1]:
                    actual.add(x)
                x = sweep(x)
                if x == root:
                    break
            first = (0,)*(n-2)
            names = set()
            i = first
            while i not in names:
                names.add(i)
                i = wall.turn(wall.outside(n, i)[0])
            expected = [s for i in names for s in schedules(wall, n, i)]
            self.assertEqual(len(expected), len(set(expected)))
            found = set()
            seen = set()
            for prefix in combinations_with_replacement(range(2, n+1), n-2):
                schedule = prefix+(n,)
                result = locate(wall, schedule)
                if result is None or result[1] not in names:
                    continue
                offset, i = result
                found.add(schedule)
                x = physical_end(n, i)
                for _ in range(offset):
                    x = sweep(x)
                self.assertEqual(x[:2], (1, schedule[0]-1))
                seen.add(x)
            self.assertEqual(found, set(expected))
            self.assertEqual(len(found), len(seen))
            self.assertEqual(actual, seen)

    def test_delays(self):
        wall = Stacks()
        for n in range(6):
            for name in product(range(3), repeat=n):
                birth, _ = wall.birth(name)
                if name:
                    parent, u = name[:-1], name[-1]
                    b, g = wall.birth(parent)
                    extra = 0 if u < g else delay(wall, b+u-g, wall.turn(parent))
                    self.assertEqual(scattering(wall, name),
                                     scattering(wall, parent)+extra)
                for mass in (birth, birth+1, birth+3):
                    total = delay(wall, mass, name)
                    self.assertGreaterEqual(total, 0)
                    term_sum = (sum(delay(wall, r, x)
                                    for r, x in delay_terms(wall, mass, name))
                                if name else mass)
                    self.assertEqual(total, term_sum)
                    physical = physical_end(mass, name)
                    self.assertEqual(total, len(encode(physical))-length(name))

    def test_reflection_and_jump(self):
        wall = Stacks()
        for x in ((0,)*7, (0,)*15, (0, 1, 1, 1, 0, 0)):
            b, g = wall.birth(x)
            for n in range(5):
                for w in product(range(3), repeat=n):
                    c, _ = wall.birth(w)
                    clock = scattering(wall, w)
                    for v in {0, 1, g-clock, g-clock-1, g-length(w)}:
                        if v < 0 or v+length(w) > g:
                            continue
                        start = x+(v,)+w
                        if v+clock <= g:
                            self.assertEqual(turn(wall, x, v, w),
                                             (wall.turn(start), wall.birth(start)))
                        for mass in (b+c-1, b+c+1):
                            result = jump(wall, mass, x, v, w)
                            if all(w) and v+clock <= g:
                                self.assertEqual(positive_jump(wall, mass, x, v, w),
                                                 result)
                            address = start
                            elapsed = visits = 0
                            for _ in range(result.counts.runs):
                                y, outside = wall.outside(mass, address)
                                address = wall.turn(y)
                                elapsed += outside+wall.zeros(mass, address)
                                visits += 1+wall.zeros(mass, address)
                            self.assertEqual(address, result.end)
                            self.assertEqual(result.counts,
                                             Count(elapsed, visits, result.counts.runs))

    def test_physical(self):
        wall = Stacks()
        x = (0,)*15
        b, g = wall.birth(x)
        for w in [(), (2,), (1, 0, 0), (0, 3, 0, 1), (2, 1, 3)]:
            for v in (317, g-length(w)):
                mass = b+wall.birth(w)[0]+1
                y = physical_end(mass, x+(v,)+w)
                result = jump(wall, mass, x, v, w)
                visits = runs = 0
                for _ in range(result.counts.period):
                    z = sweep(y)
                    runs += int(bool(y[-1]) and not z[-1])
                    visits += int(bool(z[-1]))
                    y = z
                self.assertEqual(y, physical_end(mass, result.end))
                self.assertEqual((visits, runs), (result.counts.visits,
                                                 result.counts.runs))

    def test_huge_interval(self):
        class Fixed:
            def birth(self, x):
                return 10, 10**120

        w = (3, 2, 1)
        laps = 10**100
        result = positive_jump(Fixed(), 21, (0,)*8, 18*laps, w)
        self.assertEqual(result.counts, Count(18*laps, 14*laps, 4*laps))
        self.assertEqual(result.end, (0,)*9+w)

    def test_unavailable(self):
        for operation in (jump, positive_jump):
            with self.assertRaises(ValueError):
                operation(Stacks(), 9, (), 0, ())
        with self.assertRaises(ValueError):
            turn(Stacks(), (), 0, ())


if __name__ == "__main__":
    unittest.main()
