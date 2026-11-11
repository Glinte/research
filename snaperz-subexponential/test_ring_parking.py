from collections import Counter
import random
import unittest

from arithmetic_return_family import inverse_sweep
from bulk_stationary import flux
from ring_dynamics import ring_inverse
from ring_parking import (critical_from_height, critical_height_step,
                          current_from_endpoints, parking, pinned_height_step,
                          uniform_critical_current)
from ring_spatial_basin import compile_basin
from snaperz import states
from test_bulk_stationary import compositions


def legal_parking(x, rng=None):
    y, counts = list(x), [0] * len(x)
    while True:
        ready = [i for i, a in enumerate(y) if a >= 2]
        if not ready:
            return tuple(y), tuple(counts)
        i = ready[0] if rng is None else rng.choice(ready)
        y[i] -= 1
        y[(i + 1) % len(y)] += 1
        counts[i] += 1


class RingParkingTests(unittest.TestCase):
    def test_parking_and_arbitrary_legal_orders(self):
        rng = random.Random(481)
        for n in range(1, 8):
            for mass in range(n + 1):
                for x in compositions(mass, n):
                    work = Counter()
                    p = parking(x, work)
                    for schedule in (None, rng):
                        final, counts = legal_parking(x, schedule)
                        self.assertEqual(p, dict(stable=final, odometer=counts))
                    self.assertLessEqual(sum(p['odometer']), mass * (mass - 1) // 2)
                    self.assertLessEqual(max(p['odometer']), max(0, mass - 1))
                    self.assertEqual(sum(work.values()), 3 * n)

    def test_full_current_identity(self):
        for n in range(1, 10):
            for mass in range(n + 1):
                for x in compositions(mass, n):
                    y = inverse_sweep(x * 3)[n:2 * n]
                    a, b = parking(x), parking(y)
                    correction = int(x == (1,) * n)
                    currents = tuple(flux(v, x[(i + 1) % n]) for i, v in enumerate(x))
                    self.assertEqual(a['stable'], b['stable'])
                    self.assertEqual(current_from_endpoints(x, y, all_one_steps=correction), currents)
                    self.assertEqual(b['odometer'], tuple(u - f - correction for u, f in zip(a['odometer'], currents)))
                    if mass == n:
                        result = critical_height_step(a['odometer'])
                        self.assertEqual(result['height'], b['odometer'])
                        self.assertEqual(critical_from_height(result['height']), y)

    def test_multi_step_currents_and_all_one_exception(self):
        for x in ((2, 0), (4, 0, 0, 0), (2, 1, 1, 0), (0, 1, 2),
                  (5, 0, 0, 0, 0, 0), (1,), (0, 0)):
            y, current, dwell = x, [0] * len(x), 0
            for _ in range(100):
                dwell += y == (1,) * len(y)
                current = [q + flux(a, y[(i + 1) % len(y)]) for i, (q, a) in enumerate(zip(current, y))]
                y = ring_inverse(y)
                self.assertEqual(tuple(current), current_from_endpoints(x, y, all_one_steps=dwell))
        self.assertEqual(current_from_endpoints((2, 0), (1, 1), all_one_steps=10 ** 80),
                         (1 - 10 ** 80, -10 ** 80))

    def test_ordinary_boundary_is_one_pinned_height(self):
        for n in range(1, 10):
            for x in states(n):
                h = parking(x)['odometer']
                result = pinned_height_step(h)
                self.assertEqual(result['height'], parking(inverse_sweep(x))['odometer'])
                self.assertEqual(critical_from_height(result['height']), inverse_sweep(x))
                self.assertEqual(result['terminal_one'], x[-1])

    def test_validation_and_reachability_scope(self):
        for x in ((), (-1,), (True,), (2,), (2, 1)):
            with self.assertRaises(ValueError):
                parking(x)
        for h in ((1, 1), (0, 3, 0)):
            with self.assertRaises(ValueError):
                critical_from_height(h)
        with self.assertRaises(ValueError):
            pinned_height_step((0, 1))
        for args in (((1, 0), (0, 1)), ((1,), (0,)), ((1,), (1, 0))):
            with self.assertRaises(ValueError):
                current_from_endpoints(*args)
        with self.assertRaises(ValueError):
            current_from_endpoints((2, 0), (2, 0), all_one_steps=1)
        with self.assertRaises(ValueError):
            current_from_endpoints((1,), (1,), all_one_steps=True)
        # Same parked state does not certify that these states share an orbit.
        self.assertEqual(parking((1, 1))['stable'], parking((2, 0))['stable'])
        self.assertEqual(current_from_endpoints((1, 1), (2, 0)), (-1, 0))
        self.assertEqual(ring_inverse((1, 1)), (1, 1))

    def test_uniform_initial_current_and_catalogue_scope(self):
        basin = compile_basin(8)
        sizes = {1: 1, 2: 3, 4: 19, 8: 99}
        for n in range(1, 65):
            if n % 16:
                result = uniform_critical_current(n, basin)
                self.assertEqual(result['basin_size'], sizes[n & -n])
                self.assertEqual(result['mean_current'] * result['total_states'], -result['basin_size'])
            else:
                with self.assertRaises(ValueError):
                    uniform_critical_current(n, basin)
        with self.assertRaises(ValueError):
            uniform_critical_current(3, compile_basin(8, node_cap=1))


if __name__ == '__main__':
    unittest.main()
