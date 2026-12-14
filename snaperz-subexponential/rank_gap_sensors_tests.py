"""Check the width-only path decoder and scanner phase separation."""

from math import gcd
import unittest

from local_history_seams import size
from local_history_spectrum import certificate, clock
from rank_cover import contacts
from rank_gap_leaves import cycle, leaf_path, leaf_row, retimed
from rank_gap_root import Event, graph
from rank_gap_sensors import (CASES, decode, delay, delay_tape, hidden, isolate,
                              projection, statistics, visible_interval)
from rank_gap_widths import ages
from rank_gap_word import marks, widest


class SensorTests(unittest.TestCase):
    def test_decoders(self):
        extra = 0
        for n in range(2, 16):
            lap = cycle((0,)*n)
            rows = lap[1:]+lap[:1]
            labels = [retimed(lap, t+1) for t in range(len(rows))]
            for t, events in enumerate(marks(rows)):
                for a, (r, y) in events.items():
                    self.assertEqual(decode(widest(events), a), Event(a, y))
                    v = max(labels[r+1:t+1], key=lambda x: len(x.row))
                    self.assertEqual(decode(leaf_row(v), a), Event(a, y))
                    extra += len(v.row) > len(y)
        self.assertGreater(extra, 0)

    def test_width_queries(self):
        extra = 0
        for n in range(2, 20):
            lap = cycle((0,)*n)
            p = len(lap)
            f = ages(lap)

            def width(i, j):
                self.assertLessEqual(i, j)
                return sum(d <= j-i for d in f[j % p])

            def row(t):
                return lap[t % p]

            wanted = []
            last = [0]*n
            for t, events in enumerate(marks(lap[1:]+lap[:1]), 1):
                for a, (r, y) in events.items():
                    if a == 1 or min(last[1:a]) > last[a]:
                        wanted.append((Event(a, y), t, r+1))
                for a in range(1, n):
                    if contacts(row(t)) >> a & 1:
                        last[a] = t
            actual = set()
            todo = list(visible_interval(n, 0, 4**n, width, row, True))
            self.assertEqual(todo, [item for item in wanted if len(item[0].row) == n])
            while todo:
                v, t, s = todo.pop()
                actual.add((v, t, s))
                if t-s > 1:
                    kids = list(visible_interval(v.cut, s, t-1, width, row))
                    self.assertEqual(kids, [(x, h, r) for x, h, r in wanted
                                            if s <= r < h < t and len(x.row) == v.cut])
                    todo.extend(kids)
            self.assertEqual(actual, set(wanted))
            retained = {v for v, _, _ in actual}
            productive = graph(n)[0].keys()
            self.assertTrue(productive <= retained)
            extra += len(retained-productive)
        self.assertGreater(extra, 0)

    def test_paths(self):
        for orbit in [cycle((0,)*n) for n in range(2, 15)]+[isolate(c) for c in CASES]:
            p = len(orbit)
            for t, (_, path, _) in enumerate(projection(orbit)):
                self.assertEqual([(a, t+r) for a, b, u, r in path], leaf_path(orbit, t))
                for a, b, left, right in path:
                    mask = 1 << a
                    previous = t+right-1
                    while not contacts(orbit[previous % p]) & mask:
                        previous -= 1
                    self.assertEqual(previous+1, t+left)
                    seen = 0
                    for i in range(t+left, t+right+1):
                        seen |= contacts(orbit[i % p])
                    self.assertEqual(b, next((i for i in range(1, len(orbit[0]))
                                              if not seen >> i & 1), len(orbit[0])))

    def test_actual_gaps(self):
        for case, values in zip(CASES, [(23, 8, 23, 35, 23, 23),
                                       (42, 7, 21, 34, 24, 6),
                                       (120, 20, 60, 52, 41, 6)], strict=True):
            self.assertEqual(statistics(case), values)
            orbit = isolate(case)
            d = values[2]
            for t in range(values[0]-d):
                a, b = retimed(orbit, t), retimed(orbit, t+d)
                self.assertEqual(a.cut, b.cut)
                self.assertEqual(len(a.row), len(b.row))
                self.assertEqual(a != b, len(a.row) == case.width)

    def test_marker(self):
        self.assertTrue(certificate())
        for b in (2, 3, 5):
            c = clock(b)
            for second in (False, True):
                program, initial = delay(b, second)
                self.assertEqual(c.passes, program.length)
                self.assertEqual(tuple(map(sum, zip(*(size(w) for w in delay_tape(b, second))))),
                                 (c.letters, c.mass))
                # One physical pass rotates both streams independently.
                a, b0, data = initial
                streams = [[a], [b0]]
                for p, x in zip(program.ports, data, strict=True):
                    streams[p.lane].append(x)
                stream, other = streams
                self.assertEqual(other, [0]*c.passes)
                miss = c.passes//2 if second else 0
                self.assertEqual(stream, [int(i != miss) for i in range(c.passes)])
                new = program.turn(initial)
                src = iter(stream[:-1])
                expected = tuple(0 if p.lane else next(src) for p in program.ports)
                self.assertEqual(new, (stream[-1], 0, expected))
            # The two intervals containing all hits in a period
            # are too far apart for a window of length 6T to touch both.
            self.assertLess(c.offset+11+111*14+47, c.turn)
            self.assertGreater(c.passes//2*c.turn-c.offset-c.turn, 6*c.turn)

    def test_losses(self):
        for b in range(2, 12):
            r = (2**b-1)//b
            x = hidden(b, r)
            c = clock(b)
            self.assertEqual(x.width, (2*r+2)*c.width)
            self.assertEqual(x.visible_period, c.application)
            previous = 1
            for q in x.moduli:
                self.assertEqual(gcd(previous, q), 1)
                self.assertGreater(q*q, 2**b)
                previous *= q
            self.assertEqual(previous*x.visible_period, x.period)
            self.assertEqual(x.remaining(r), 1)
            for i, q in enumerate(sorted(x.moduli, reverse=True)):
                self.assertEqual(x.remaining(i), q*x.remaining(i+1))
