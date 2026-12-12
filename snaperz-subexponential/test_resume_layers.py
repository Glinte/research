import unittest

from facilitated_sweep import gaps, layers, scheduled
from resume_layers import resume, retime
from snaperz import reference_count, states, sweep


class ResumeTests(unittest.TestCase):
    def test_change_of_order(self):
        for n in range(1, 10):
            u, v = layers(n)
            for x in states(n):
                y = retime(x)
                self.assertEqual(y[-1], gaps(x)[-1])
                self.assertEqual(scheduled(scheduled(y, u), v), retime(sweep(x)))

    def test_every_phase(self):
        ambiguous = 0
        for n in range(1, 17):
            answer = reference_count(n)
            p = answer["period"]
            orbit = [(n,)+(0,)*(n-1)]
            for _ in range(p-1):
                orbit.append(sweep(orbit[-1]))
            for s in range(p+2):
                for tail in {1, min(n, 2), max(1, n//3)}:
                    hit = resume(orbit[s % p], s, tail)
                    self.assertEqual(hit.multiple, (2*s//p+1)*p)
                    self.assertEqual(hit.scanned, hit.multiple-2*s)
                    self.assertEqual(hit.first_tail_hit, next(
                        (j for j in range(s+1, hit.multiple//2+1)
                         if any(orbit[j % p][-tail:])), None))
                    if hit.unique():
                        self.assertEqual(hit.result(n), answer)
                    else:
                        ambiguous += 1
                        with self.assertRaises(ValueError):
                            hit.result(n)
        self.assertGreater(ambiguous, 0)

    def test_caps(self):
        x = (1,)*11
        hit = resume(x, 10)
        self.assertEqual(resume(x, 10, limit=hit.scanned), hit)
        self.assertIsNone(resume(x, 10, limit=hit.scanned-1))
        with self.assertRaises(ValueError):
            resume(x, -1)
