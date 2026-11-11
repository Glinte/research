import unittest

from balanced_prefix_erasures import PrefixEraser
from eroding_prefix import erase_step
from snaperz import states


class BalancedPrefixErasureTests(unittest.TestCase):
    def test_every_balanced_prefix_on_small_domains(self):
        for n in range(9):
            for source in states(n):
                eraser = PrefixEraser(source)
                reference = {k: source[:k] for k in eraser.labels}
                times = {}
                for time in range(13):
                    for k, state in reference.items():
                        self.assertEqual(eraser.endpoint(k), state, (source, k, time))
                        if not state:
                            times.setdefault(k, time)
                        self.assertEqual(eraser.times.get(k), times.get(k))
                    self.assertEqual(eraser.endpoint(0), ())
                    widths = [g.width for g in eraser.groups]
                    self.assertEqual(widths, sorted(set(widths)))
                    self.assertLessEqual(len(widths), len(eraser.state))
                    eraser.step()
                    reference = {k: erase_step(state) for k, state in reference.items()}

    def test_positive_test_handles_a_boundary_pull(self):
        eraser = PrefixEraser((1, 2, 0))
        eraser.step()
        self.assertEqual(eraser.state, (3, 0, 0))
        self.assertEqual(eraser.endpoint(1), ())
        self.assertEqual(eraser.times[1], 1)
        with self.assertRaises(ValueError):
            eraser.endpoint(2)

    def test_exact_small_plateaus_and_work(self):
        eraser = PrefixEraser((1,) * 31)
        result = eraser.advance(500)
        self.assertEqual(result['status'], 'empty')
        self.assertEqual(result['ticks'], 451)
        self.assertEqual([(e['first_width'], e['last_width'], e['time'])
                          for e in result['erased']],
                         [(1, 1, 1), (2, 3, 3), (4, 7, 9), (8, 15, 23),
                          (16, 31, 451)])
        self.assertEqual(len(eraser.times), 32)
        before = eraser.record()
        eraser.advance(100)
        self.assertEqual(eraser.record(), before)

    def test_caps_include_survival_lower_bounds(self):
        eraser = PrefixEraser((1,) * 40)
        result = eraser.advance(475)
        self.assertEqual(result['status'], 'step_cap')
        self.assertEqual(result['remaining_groups'], [
            {'first_width': 32, 'last_width': 40, 'prefix_count': 9,
             'remaining_width': 24, 'erasure_time_lower_bound': 499}])
        for k in range(32, 41):
            self.assertNotIn(k, eraser.times)
        eraser.advance(1848)
        self.assertFalse(eraser.state)
        self.assertEqual(eraser.times[40], 2323)

    def test_non_erodible_inputs_are_not_declared_empty(self):
        eraser = PrefixEraser((1, 2, 1, 0))
        result = eraser.advance(100)
        self.assertEqual(result['status'], 'step_cap')
        self.assertEqual(eraser.times, {0: 0, 1: 1})
        self.assertEqual(result['remaining_groups'][0]['remaining_width'], 4)

    def test_validation(self):
        for source in [(0, 2), (2,), (-1, 3), (True,), (1.0,)]:
            with self.assertRaises(ValueError):
                PrefixEraser(source)
        eraser = PrefixEraser(())
        self.assertEqual(eraser.advance(0)['status'], 'empty')
        for cap in [-1, True, 0.5]:
            with self.assertRaises(ValueError):
                eraser.advance(cap)


if __name__ == '__main__':
    unittest.main()
