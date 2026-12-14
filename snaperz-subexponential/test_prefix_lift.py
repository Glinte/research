"""Verify physical lifts by individual ordinary sweeps."""

from collections import Counter
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from local_score_obstruction import sector
from peak_gap_code import encode
from peak_gap_terminal import slack
from prefix_lift import EvenComponent, Lift, advance, count, even_component, even_edges, start
from prefix_thresholds import Arc, arc, component
from reflection_bridge import contact_reflection_diagonal
from snaperz import reference_count, states, sweep
from test_prefix_vertical import components


def slot(x):
    a, b = sweep(x.tail)
    return 100*(1+x.surplus)+10*a+b


def permute(slot, cycle, exponent):
    if slot in cycle:
        return cycle[(cycle.index(slot)+exponent) % len(cycle)]
    return slot


def two_hidden(x, edge):
    """Conjugated slots, with the three stated local permutations."""
    i = slot(x)
    delta = slack(edge.end)
    h = edge.positive-x.surplus+delta
    if delta == 2:
        return i
    if delta == 1:
        return permute(i, (210, 300), h)
    i = permute(i, (111, 120), edge.zeros)
    i = permute(i, (210, 300), 1)
    return permute(i, (111, 201, 120, 300, 210), h)


class PrefixLiftTest(unittest.TestCase):
    @unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
    def test_inverse_audit(self):
        source = Path(__file__).with_name("prefix_lift_audit.cpp")
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp)/"audit"
            subprocess.run(["g++", "-std=c++17", "-O3", source, "-o", exe], check=True)
            for n, p, visits, fours in [
                (4, 6, 1, 1), (20, 470, 73, 73), (24, 942, 58, 58),
                (30, 4702, 108, 72), (50, 439822, 71672, 8),
                (66, 74828050, 204914, 26878),
            ]:
                row = subprocess.check_output([exe, str(n), str(p)], text=True)
                self.assertEqual(row.strip(), f"{n},{p},{visits},{fours}")
            for n, cap, status in [(4, 5, 1), (3, 5, 2), (96, 5, 2), (4, 0, 2)]:
                result = subprocess.run([exe, str(n), str(cap)], capture_output=True)
                self.assertEqual(result.returncode, status)
                self.assertFalse(result.stdout)

    def test_passages(self):
        for n in range(2, 10):
            for x in states(n):
                for m in range(2, n+1):
                    if x[m-2] < 2 or x[m-1]:
                        continue
                    source = Lift(x[:m-2], sum(x[:m])-m, x[m:])
                    edge = arc(source.label, source.surplus)
                    result = advance(source, edge)
                    y = x
                    visits = 0
                    for j in range(result.ticks):
                        self.assertEqual(y[m-1] == 0, j < edge.zeros)
                        if j:
                            self.assertFalse(y[m-2] >= 2 and not y[m-1])
                        visits += y[-1]
                        y = sweep(y)
                    self.assertEqual(result.visits, visits)
                    self.assertEqual(result.end.row(), y)
                    if n-m == 2:
                        self.assertEqual(slot(result.end), two_hidden(source, edge))

    def test_periods(self):
        for n in range(2, 26):
            expected = reference_count(n)
            for d in range(n-1):
                self.assertEqual(count(n, d), expected)

    def test_long_clocks(self):
        source = Lift((), 0, (1, 1))
        short = advance(source, Arc((), 3, 5))
        copies = 10**60
        long = advance(source, Arc((), 3+2*copies, 5+5*copies))
        self.assertEqual(short.end, long.end)
        self.assertEqual(long.visits-short.visits, 3*copies)
        self.assertEqual(long.ticks-short.ticks, 7*copies)

    def test_one_label(self):
        origin = start(19)
        v = origin.label
        for s in range(3):
            self.assertEqual(arc(v, s), Arc(v, 31, 436+s))
        middle = advance(origin, arc(v, 2))
        self.assertEqual(middle.end, Lift(v, 0, (2, 0)))
        self.assertEqual(advance(middle.end, arc(v, 0)).end, origin)
        self.assertEqual(count(19)['period'], 936)

    def test_lap_parity(self):
        for m in range(2, 9):
            xs = tuple(states(m+2))
            root = (m+2,)+(0,)*(m-1)
            graph = components((x[:m] for x in xs),
                               [(x[:m], sweep(x)[:m]) for x in xs])
            reached = next(c for c in graph if root in c)
            lifts = [x for x in xs if x[:m] in reached]
            laps = components(lifts, [(x, sweep(x)) for x in lifts])
            c = component(m, 2)
            top = components(c.labels, [(v, arc(v, 2).end) for v in c.labels])
            self.assertEqual(len(laps) % 2, (len(top)+c.rows[0]+c.positive[1]) % 2)

    def test_every_even_erodible_lap(self):
        for n in range(4, 13, 2):
            c = EvenComponent({}, {})
            for v in states(n-4):
                if not v or (sector(v) == 1 and encode(v) is not None):
                    c.lower[v], c.upper[v] = even_edges(v)
            predicted = Counter((p, t) for p, t, _ in c.laps())
            actual = Counter()
            seen = set()
            # Every such lap has an S_1 phase ending in 20.
            for y in states(n-2):
                if sector(y) != 1 or encode(y) is None:
                    continue
                x = y+(2, 0)
                if x in seen:
                    continue
                t = visits = 0
                while x not in seen:
                    seen.add(x)
                    t += 1
                    visits += x[-1]
                    x = sweep(x)
                actual[t, visits] += 1
            self.assertEqual(actual, predicted)

    def test_even_components(self):
        for n in range(4, 27, 2):
            c = even_component(n)
            laps = list(c.laps())
            self.assertEqual(laps[0].period, reference_count(n)['period'])
            self.assertEqual(sum(f.period for f in laps),
                             sum(a.ticks for t in c for a in t.values()))
            self.assertEqual(2*sum(f.visits for f in laps),
                             sum(a.ticks for a in c.lower.values()))
            vertices = sum(len(components(t, [(v, a.end) for v, a in t.items()]))
                           for t in c)
            gap = len(c.lower)+2-vertices-len(laps)
            self.assertGreaterEqual(gap, 0)
            self.assertEqual(gap % 2, 0)

    def test_packed_suffix_parity(self):
        lower = {(2, 0), (1, 1)}
        for n in range(4, 33, 2):
            root = (n,)+(0,)*(n-1)
            x = root
            ticks = visits = fours = 0
            lap = set()
            bits = []
            previous = 0
            while True:
                ticks += 1
                lap.add(x)
                visits += x[-1]
                fours += x[-4:] == (4, 0, 0, 0)
                if ticks % 2:
                    bit = int(x[-2:] == (2, 0))
                    self.assertEqual(bit, previous)
                    if bits:
                        self.assertEqual(x[-4:] == (4, 0, 0, 0), bits[-1] > bit)
                    bits.append(bit)
                previous = x[-1]
                x = sweep(x)
                if x == root:
                    break
            self.assertEqual(bits[0], previous)
            self.assertEqual(root[-4:] == (4, 0, 0, 0), bits[-1] > bits[0])
            word = ''.join(map(str, bits[1:]+bits[:1]))
            self.assertEqual(word, word[::-1])
            runs = [len(t) for t in word.split('0') if t]
            self.assertEqual(len(runs), fours)
            self.assertEqual(fours == 1, n in (4, 6, 10, 18))
            self.assertEqual(fours == 1, sum(y[-1] for y in lower) <= 2)
            odds = [k for k, count in Counter(runs).items() if count % 2]
            self.assertLessEqual(len(odds), 1)
            if odds:
                self.assertEqual(odds[0] % 2, ticks//2 % 2)
            self.assertEqual(visits % 2, (ticks//2 % 2)*(fours % 2))
            rho = sum(y[:-2]+(4, 0, 0, 0) in lap for y in lower if y[-2:] == (2, 0))
            overlap = sum(y+(2, 0) in lap for y in lower)
            c0 = (n-2,)+(0,)*(n-3)+(2, 0) in lap
            q0 = len(lower)//2
            self.assertEqual(rho*visits % 2, overlap % 2)
            self.assertEqual(overlap % 2, ((1+q0)*rho + q0*c0) % 2)
            lower = lap
            if n <= 26:
                c = even_component(n)
                self.assertEqual(next(c.laps()).labels, fours)
                p = lambda v: contact_reflection_diagonal(v) if v else ()
                a = start(n).label
                self.assertEqual(c.upper[a], (p(a), 2*n-4))
                for table in c:
                    for v, (w, length) in table.items():
                        self.assertEqual(table[p(w)], (p(v), length))
