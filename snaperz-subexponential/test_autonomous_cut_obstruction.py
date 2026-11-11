import unittest

from autonomous_cut_obstruction import (component_widths, expansion_state,
                                        flux_sweep, interval_certificate,
                                        low_source, seed)
from color_floor_profiles import floor_plan
from local_score_obstruction import sector
from scalar_counter import _advance
from snaperz import states


class AutonomousCutTests(unittest.TestCase):
    def test_flux_and_finest_partition(self):
        # All intermediate powers must factor, not merely the last endpoint.
        for n in range(1, 7):
            for source in states(n):
                full = [source]
                for _ in range(3):
                    current = list(full[-1])
                    _advance(current)
                    after, flux = flux_sweep(full[-1])
                    self.assertEqual(after, tuple(current))
                    for cut, value in enumerate(flux, 1):
                        self.assertEqual(value, sum(full[-1][:cut]) - sum(after[:cut]))
                    full.append(after)
                certificate = interval_certificate(source, 3)
                active = {w['cut'] for w in certificate['first_active_witnesses']}
                for cut in range(1, n):
                    left, right = list(source[:cut]), list(source[cut:])
                    agrees = True
                    for t in range(1, 4):
                        _advance(left)
                        _advance(right)
                        agrees &= tuple(left + right) == full[t]
                    self.assertEqual(agrees, cut not in active)

    def test_family_expansion_and_native_floor(self):
        for n in range(6, 130, 2):
            root = seed(n)
            current = list(root)
            for t in range(n - 2):
                self.assertEqual(tuple(current), expansion_state(n, t))
                self.assertIn(sector(tuple(current)), (0, 1))
                _advance(current)
            source = low_source(n)
            self.assertEqual(source, expansion_state(n, n - 4))
            self.assertEqual(max(source), 3)
            for word in (root, source):
                plan = floor_plan(word)
                self.assertEqual((plan.kappa, plan.cuts), (2, (n - 1, n)))
            _, flux = flux_sweep(source)
            self.assertEqual(flux, (1,) * (n - 3) + (0, 0))
            self.assertEqual(component_widths(n, range(1, n - 2)), (n - 2, 1, 1))

    def test_short_cycles_have_the_claimed_peak_and_cuts(self):
        for n in range(6, 25, 2):
            root = seed(n)
            current = root
            active, peaks, maximum = set(), 0, 0
            for time in range(10000):
                maximum = max(maximum, max(current))
                self.assertEqual(current[-2:], (0, 0))
                if current[0] == n - 2:
                    self.assertEqual(current, root)
                    peaks += 1
                current, flux = flux_sweep(current)
                active.update(i for i, f in enumerate(flux, 1) if f)
                if current == root:
                    break
            else:
                self.fail('explicit test cycle cap reached')
            self.assertGreaterEqual(time + 1, n - 2)
            self.assertEqual((maximum, peaks), (n - 2, 1))
            self.assertEqual(component_widths(n, active), (n - 2, 1, 1))

    def test_scope_and_caps(self):
        self.assertEqual(component_widths(0, ()), ())
        self.assertEqual(interval_certificate((3, 0, 0), 0)['component_widths'], (1, 1, 1))
        for width in (4, 7, True):
            with self.assertRaises(ValueError):
                seed(width)
        with self.assertRaises(ValueError):
            expansion_state(8, 6)
        with self.assertRaises(ValueError):
            interval_certificate(seed(8), 11, sweep_cap=10)
        with self.assertRaises(ValueError):
            flux_sweep((2, -1))


if __name__ == '__main__':
    unittest.main()
