import unittest

from terminal_aligned import Complete, Run, Stop, trim
from terminal_barrier import observed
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
