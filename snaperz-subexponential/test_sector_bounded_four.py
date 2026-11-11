import unittest

from bounded_four_wave import wave_state
from local_score_obstruction import sector
from sector_bounded_four import recognize, advance, dyck_background
from sector_four_certificate import build_certificate
from snaperz import states, sweep


class SectorBoundedFourTests(unittest.TestCase):
    def test_exact_local_certificate_closure(self):
        result = build_certificate()
        self.assertEqual(result['head_stats']['vertices'], 90)
        self.assertEqual(len(result['head_traces']), 10)
        self.assertEqual(len(result['profiles']), 112)
        self.assertEqual(len(result['records']), 112)
        self.assertEqual(sum(r['vertices'] for r in result['records']), 31248)
        self.assertEqual(sum(r['phase_zero_traces'] for r in result['records']), 146)

    def test_complete_small_sector_cycles(self):
        for width in range(2, 11, 2):
            seen = set()
            for root in states(width):
                if sector(root) is None or root in seen:
                    continue
                orbit, current = [], root
                while current not in seen:
                    seen.add(current)
                    orbit.append(current)
                    current = sweep(current)
                self.assertEqual(current, root)
                capped = max(map(max, orbit)) <= 4
                for phase in orbit:
                    work = {}
                    form = recognize(phase, work)
                    self.assertEqual(form is not None, capped)
                    self.assertLessEqual(work.get('sweeps', 0), 12)
                    if capped:
                        self.assertEqual(form.period, len(orbit))
                        self.assertIn(form.period, (2, 4, 6, 12))

    def test_every_allowed_period_and_terminal_count(self):
        examples = {2: (1, 1), 4: (1, 3, 1, 1, 0, 0),
                    6: (4, 0, 0, 0), 12: (1, 1, 3, 1, 0, 2, 0, 0)}
        for period, root in examples.items():
            form = recognize(root)
            self.assertEqual(form.period, period)
            for duration in (0, 1, 13, 47):
                current, visits = root, 0
                for _ in range(duration):
                    visits += current[-1]
                    current = sweep(current)
                result = advance(root, duration)
                self.assertEqual(result['endpoint'], current)
                self.assertEqual(result['terminal_visits'], visits)

    def test_cap_and_sector_are_essential(self):
        # This native cap-five cycle has period thirty.
        cap_five = (1, 1, 3, 1, 0, 2, 0, 2, 0, 0)
        self.assertIsNone(recognize(cap_five))
        current = cap_five
        for elapsed in range(19):
            self.assertEqual(max(current) > 4, elapsed == 18)
            current = sweep(current)
        # Outside the sector, cap-four waves have unbounded periods.
        self.assertIsNone(recognize(wave_state(101)))
        with self.assertRaises(ValueError):
            advance(cap_five, 10)

    def test_large_background_and_time(self):
        pair = (1, 3, 1, 1, 0, 4, 0, 2, 0, 0)
        root = pair*1000+(0,)*2000
        result = advance(root, 10**100+7)
        self.assertEqual(result['primitive_period'], 4)
        self.assertEqual(result['terminal_visits'], 0)
        self.assertEqual(result['construction']['sweeps'], 4)
        current = root
        for _ in range(3):
            current = sweep(current)
        self.assertEqual(result['endpoint'], current)

    def test_validation(self):
        for invalid in ((), (0, 2), (1, 0), (True,)):
            with self.assertRaises(ValueError):
                recognize(invalid)
        for duration in (-1, True, 1.5):
            with self.assertRaises(ValueError):
                advance((1, 1), duration)
        for path in ((), (-1, 1), (1,), (True, -1), (1, 0, -1)):
            with self.assertRaises(ValueError):
                dyck_background(path)


if __name__ == '__main__':
    unittest.main()
