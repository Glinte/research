import shutil
import subprocess
import tempfile
import unittest
from itertools import combinations_with_replacement, groupby, product
from pathlib import Path

from peak_gap_code import decode, encode
from prefix_carrier import right_code
from snaperz import sweep
from wall_interior import (Count, children, delay, delay_terms, head_blocks,
                           jump, length, locate, parent, positive_jump,
                           scattering, schedules, turn)
from wall_schedule import Schedule, replay
from wall_stacks import Stacks


def physical_end(mass, address):
    bits = (1,)+tuple(bit for v in address for bit in (0,)*v+(1,))
    x = decode(bits)
    return x+(mass-sum(x),)


def branching(numbers):
    a, b = sorted([*numbers, -1, -1], reverse=True)[:2]
    return max(a, b+1)


def schedule_stats(n):
    """Reference using only positive queries on explicit wall addresses."""
    wall = Stacks()
    start = i = (0,)*(n-2)
    layer = {}
    while True:
        if delay(wall, n, i):
            layer[n, i] = (1, 0, 0, 0)
        i = wall.turn(wall.outside(n, i)[0])
        if i == start:
            break
    states = width = len(layer)
    classes = min_width = 1
    edges = 0
    for _ in range(n-2):
        parents = {}
        for (m, x), info in layer.items():
            first = True
            for r, w in delay_terms(wall, m, x):
                if delay(wall, r, w):
                    parents.setdefault((r, w), []).append((m, info, first))
                    first = False
                    edges += 1
        layer = {}
        ids = {}
        for key, out in parents.items():
            signature = frozenset((m, info[1]) for m, info, _ in out)
            layer[key] = (sum(info[0] for _, info, _ in out),
                          ids.setdefault(signature, len(ids)),
                          branching(info[2] for _, info, _ in out),
                          branching(info[3] for _, info, first in out if first))
        states += len(layer)
        width = max(width, len(layer))
        classes += len(ids)
        min_width = max(min_width, len(ids))
    return (n, sum(m*info[0] for (m, _), info in layer.items()),
            sum(info[0] for info in layer.values()), states, edges, classes,
            width, min_width, branching(info[2] for info in layer.values()),
            branching(info[3] for info in layer.values()))


def forest_stats(n, mode="--forest"):
    wall = Schedule()
    trees, roots = wall.forest(n)
    if mode != "--forest":
        shapes, ids = {}, []
        for h, m, children in trees:
            flag = bool(children) and trees[children[-1]].mass < m
            key = (h, flag if mode == "--shape" else False,
                   tuple(ids[j] for j in children))
            ids.append(shapes.setdefault(key, len(shapes)))
        roots = tuple(ids[j] for j in roots)
        trees = list(shapes)
    positive = []
    for h, _, word in trees:
        positive.append(h == 1 or any(positive[j] for j in word))
    lists = [roots]+[x[2] for x in trees]
    runs = [i for word in lists for i, _ in groupby(word)]
    return (n, wall.count(n).period, sum(positive), len(trees)-sum(positive),
            sum(map(len, lists)), len(runs), sum(not positive[i] for i in runs))


class InteriorTest(unittest.TestCase):
    def test_physical_return_counter(self):
        for n in range(1, 25):
            solver = Schedule()
            self.assertEqual(solver.count(n), Stacks().count(n))
            root = (n,)+(0,)*(n-1)
            x = root
            reached = set()
            rows = []
            while True:
                rows.append(x)
                # Check that every table query is a physical pull and conversely.
                for h in range(1, n):
                    if x[h] and sweep(x[:h])[-1] == 1:
                        reached.add(x[:h+1])
                x = sweep(x)
                if x == root:
                    break
            self.assertEqual(reached, set(solver.returns))
            self.assertEqual(replay(n, *solver.forest(n)), tuple(zip(*rows)))
            if n > 1:
                self.assertEqual(sum(r.positive for r in solver.returns.values()),
                                 schedule_stats(n)[3])

    @unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
    def test_schedule_measure(self):
        source = Path(__file__).with_name("wall_schedule_measure.cpp")
        with tempfile.TemporaryDirectory() as folder:
            program = Path(folder)/"schedules"
            subprocess.run(["g++", "-std=c++17", "-O2", source, "-o", program],
                           check=True)
            widths = [*range(2, 23), 26, 30, 34]
            output = subprocess.check_output([program, *map(str, widths)], text=True)
            rows = [tuple(map(int, line.split())) for line in output.splitlines()]
            self.assertEqual(rows, [schedule_stats(n) for n in widths])
            for mode in ("--forest", "--shape", "--bare"):
                output = subprocess.check_output([program, mode, *map(str, widths)],
                                                 text=True)
                rows = [tuple(map(int, line.split())) for line in output.splitlines()]
                self.assertEqual(rows, [forest_stats(n, mode) for n in widths])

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
