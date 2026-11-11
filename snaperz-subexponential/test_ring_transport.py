from collections import Counter
from fractions import Fraction
import unittest

from arithmetic_return_family import inverse_sweep
from bulk_stationary import flux
from ring_transport import compile_transport, rigid_zero_certificate, sector_count
from test_bulk_stationary import compositions


def reference(x):
    n = len(x)
    return inverse_sweep(x * 3)[n:2 * n]


class RingTransportTests(unittest.TestCase):
    def test_recognition_and_first_failure(self):
        for n in range(1, 8):
            for mass in range(n + 3):
                counts = Counter()
                for x in compositions(mass, n):
                    certificate = rigid_zero_certificate(x)
                    first, y = None, x
                    limit = certificate.get('failure_clock', 1)
                    for t in range(1, limit + 1):
                        y = reference(y)
                        if tuple(a == 0 for a in y) != tuple(x[(i + t) % n] == 0 for i in range(n)):
                            first = t
                            break
                    if certificate['status'] == 'outside':
                        self.assertEqual(first, certificate['failure_clock'])
                        self.assertLessEqual(first, n)
                        self.assertIsNone(compile_transport(x))
                    else:
                        self.assertIsNone(first)
                        self.assertNotEqual(rigid_zero_certificate(y)['status'], 'outside')
                        counts[x.count(0)] += 1
                self.assertEqual(counts, Counter({k: sector_count(n, mass, k)
                                                 for k in range(n + 1) if sector_count(n, mass, k)}))

    def test_complete_cycles_and_observations(self):
        for n in range(1, 7):
            for mass in range(n, n + 4):
                for x in compositions(mass, n):
                    model = compile_transport(x)
                    if model is None:
                        continue
                    y, visits, first, current = x, [0] * n, [None] * n, 0
                    for t in range(1, model.period + 1):
                        current += sum(flux(y[i], y[(i + 1) % n]) for i in range(n))
                        y = reference(y)
                        visits = [v + (a == 1) for v, a in zip(visits, y)]
                        for i, a in enumerate(y):
                            if a == 1 and first[i] is None:
                                first[i] = t
                        self.assertEqual(y == x, t == model.period)
                        i = t % n
                        result = model.power(t, observed=i)
                        self.assertEqual(result['endpoint'], y)
                        self.assertEqual(result['observed_one_visits'], visits[i])
                        self.assertEqual(result['parity'], visits[i] % 2)
                    for i in range(n):
                        self.assertEqual(model.first_one(observed=i), first[i])
                        huge = 10 ** 60 * model.period
                        result = model.power(huge, observed=i)
                        self.assertEqual(result['endpoint'], x)
                        self.assertEqual(result['observed_one_visits'], 10 ** 60 * visits[i])
                    self.assertEqual(model.mean_flux(), Fraction(current, n * model.period))

    def test_multiple_zeros_and_repeated_cargo(self):
        for x in ((0, 1, 3, 0, 2, 2), (0, 1, 2, 2, 0, 2, 4, 3),
                  (0, 1, 2, 2, 3, 0, 1, 2, 2), (0, 1, 2) * 7):
            model = compile_transport(x)
            self.assertIsNotNone(model)
            y, counts = x, [0] * len(x)
            for t in range(2 * model.period + 2):
                for i in range(len(x)):
                    result = model.power(t, observed=i)
                    self.assertEqual(result['endpoint'], y)
                    self.assertEqual(result['observed_one_visits'], counts[i])
                y = reference(y)
                counts = [v + (a == 1) for v, a in zip(counts, y)]

    def test_orbit_membership_and_relative_phase(self):
        for n in range(1, 7):
            for mass in range(n, n + 4):
                members = [x for x in compositions(mass, n) if compile_transport(x) is not None]
                for x in members:
                    model = compile_transport(x)
                    times, y = {}, x
                    for t in range(model.period):
                        times[y] = t
                        self.assertEqual(model.time_to(y), t)
                        y = reference(y)
                    for y in members:
                        self.assertEqual(model.time_to(y), times.get(y))
        # Both necklaces agree, but the required cargo shift is odd and each
        # complete zero-pattern circuit shifts cargo by two.
        x = (0, 1, 3, 0, 1, 2, 2, 2)
        y = (0, 1, 2, 0, 2, 2, 2, 2)
        self.assertIsNotNone(compile_transport(y))
        self.assertIsNone(compile_transport(x).time_to(y))
        self.assertIsNone(compile_transport(x).time_to((1,)))
        self.assertIsNone(compile_transport(x).time_to((1,) * len(x)))
        self.assertIsNone(compile_transport((0, 1, 2)).time_to((0, 1, 3)))

    def test_critical_sector_and_one_zero_formula(self):
        for n in range(1, 201):
            self.assertEqual(sum(sector_count(n, n, k) for k in range(n + 1)),
                             1 + 3 * (n % 3 == 0))
        for n in range(3, 71):
            x = (0, 1) + (2,) * (n - 3) + (10 ** 80,)
            model = compile_transport(x)
            self.assertEqual(model.period, n * (n - 1))
            # Full time and mass may be binary-encoded; no trajectory is built.
            work = Counter()
            model = compile_transport(x, work)
            result = model.power(10 ** 120)
            self.assertEqual(sum(result['endpoint']), sum(x))
            self.assertEqual(result['endpoint'], model.power(10 ** 120 % model.period)['endpoint'])
            self.assertEqual(work['progression_entries'], n - 1)
            self.assertLessEqual(work['progression_queries'], 2)

    def test_fixed_cases_and_validation(self):
        for x in ((0,), (0, 0), (1,), (1, 9, 2)):
            model = compile_transport(x)
            result = model.power(10 ** 50)
            self.assertEqual(result['endpoint'], x)
            self.assertEqual(result['observed_one_visits'], 10 ** 50 * (x[-1] == 1))
        for x in ((), (-1, 2), (True, 1), (1.0,)):
            with self.assertRaises(ValueError):
                compile_transport(x)
        model = compile_transport((0, 1, 2))
        for time in (-1, True, 2.0):
            with self.assertRaises(ValueError):
                model.power(time)
        for cell in (-1, 3, True, 1.0):
            with self.assertRaises(ValueError):
                model.power(0, observed=cell)
            with self.assertRaises(ValueError):
                model.first_one(observed=cell)
        for args in ((0, 0, 0), (3, -1, 1), (3, 4, 4), (True, 1, 0)):
            with self.assertRaises(ValueError):
                sector_count(*args)


if __name__ == '__main__':
    unittest.main()
