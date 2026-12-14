import unittest

from snaperz import states, sweep
from terminal_aligned import Aligned, Complete, Run, Stop, trim
from terminal_barrier import observed
from terminal_component import packed
from terminal_passage import literal
from terminal_table import row
from test_terminal_atoms import vertices


def walk(v, k):
    p = Complete.turn(v)
    for _ in range(k-1):
        p = p.then(Complete.turn(p.end))
    return p


class FirstHitTest(unittest.TestCase):
    def test_shortening(self):
        for n in range(2, 10):
            for v in vertices(n):
                literal = observed(v)
                p = Complete.turn(v)
                for k in range(1, 5):
                    small = p.shorten()
                    self.assertEqual(small.start, literal.reduce()[0].start)
                    self.assertEqual(small, walk(small.start, k))
                    self.assertEqual(p.exact(p.ticks-1),
                                     Run.start(row(v)).extend(p.ticks-1))
                    p = p.then(Complete.turn(p.end))
                    literal = literal.then(observed(literal.end))

    def test_stops(self):
        lifted = 0
        for n in range(2, 11):
            for v in vertices(n):
                if v.lower:
                    continue
                p = Complete.turn(v)
                earlier = None
                for k in range(1, 6):
                    if p.visits:
                        s = p.stop()
                        self.assertEqual(s.deadline-s.hit,
                                         n-int(p.end.lower)+len(p.end.turn.code))
                        r = Run.start(row(v)).extend(s.deadline)
                        self.assertEqual(s.hits, trim(r.hits, s.deadline, True))
                        self.assertEqual(s.hit, r.hits[-1])
                        if earlier is not None:
                            self.assertEqual(earlier.then(Complete.turn(earlier.end).stop()), s)
                        u, t = s.reduce(v)
                        self.assertEqual(p.shorten().start, u)
                        self.assertEqual(walk(u, k).stop(), t)
                        q = s.deadline-t.deadline
                        if q:
                            lifted += 1
                            x = v.turn.z[:q]
                            test = Run.start(x).extend(s.deadline)
                            self.assertEqual(t.lift(test), s)
                            hit = test.hits[-1]
                            if hit:
                                d = hit+q-1
                                seen = test.extend(max(d, test.ticks))
                                probe = Stop(hit, d, trim(seen.hits, d, True))
                                self.assertEqual(t.lift(probe), s)
                        break
                    earlier = p
                    p = p.then(Complete.turn(p.end))
        self.assertGreater(lifted, 0)


class AlignedTest(unittest.TestCase):
    def test_packed(self):
        for n in range(1, 27):
            expected = packed(n)
            for h in (1, 11):
                table = Aligned(h)
                got = table.packed(n)
                for k, v in vars(got).items():
                    self.assertEqual(v, expected[k])
                if n == 25 and h == 1:
                    for event in ("stop_lift", "stored_stop", "local", "failed"):
                        self.assertGreater(table.work[event], 0)

    def test_all_blocks(self):
        table, direct = Aligned(), Aligned()
        for n in range(2, 9):
            for v in vertices(n):
                for need in (2, 9, 17, 47):
                    for mode in ("power", "watch"):
                        if mode == "watch" and v.lower:
                            continue
                        actual = table._block(v, need, mode, {})
                        self.assertEqual(actual, direct._direct(v, need, mode))
        for event in ("left", "right", "stop_exact", "exact"):
            self.assertGreater(table.work[event], 0)

    def test_probes(self):
        table = Aligned()
        for n in range(1, 8):
            for i, x in enumerate(states(n)):
                ticks = 21+i % 11
                want = Run.start(x).extend(ticks)
                self.assertEqual(table._probe(x, ticks, False, {}), want)
                got = table._probe(x, ticks, True, {})
                if not want.hits[-1]:
                    self.assertEqual(got, want)
                else:
                    self.assertIsInstance(got, Stop)
                    self.assertEqual(got.hit, want.hits[-1])
                    hits = Run.start(x).extend(got.deadline).hits
                    self.assertEqual(got.hits, trim(hits, got.deadline, True))

    def test_long_powers(self):
        table = Aligned()
        ticks = 2**103+23
        for x in ((3, 1, 0, 2, 0, 0), (3, 1, 0, 2, 0, 0, 1), (6, 0, 0, 0, 0, 0)):
            p, y = 1, sweep(x)
            while y != x:
                y, p = sweep(y), p+1
            expected = literal(x, ticks % p)
            self.assertEqual(table.power(x, ticks), expected)
            self.assertEqual(table.power(x, ticks, True),
                             expected if literal(x, p, True) else None)
