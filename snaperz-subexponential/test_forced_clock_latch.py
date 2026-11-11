from itertools import product
import unittest

from arithmetic_return_family import inverse_sweep
from eroding_prefix import ErasureClassifier
from forced_clock_latch import (capture_until_latched, eventual_state,
                                forced_inverse_step, normal_form)
from snaperz import states


class ForcedClockTests(unittest.TestCase):
    def test_clipped_clock_on_nonnegative_words(self):
        for width in range(1, 5):
            for word in product(range(3), repeat=width):
                for base in (1, 3):
                    ordinary, forced = word, word+(base,)
                    first = 0 if word[-1] else None
                    for elapsed in range(1, 24):
                        ordinary = inverse_sweep(ordinary)
                        if first is None and ordinary[-1]:
                            first = elapsed
                        forced = forced_inverse_step(forced)
                        self.assertEqual(forced[-1], base+min(elapsed, first)
                                         if first is not None else base+elapsed)

    def test_normal_forms_and_core_on_all_small_catalan_states(self):
        classifier = ErasureClassifier()
        for width in range(1, 8):
            for word in states(width):
                for base in (1, 4):
                    form = normal_form(word, base)
                    self.assertEqual(form['core_width'], classifier.classify(word)[0])
                    self.assertEqual(form['transient'], sum(r['clock'] for r in form['hits']))
                    cycle_work = len(form['residual_cycle']) if form['core_width'] else 0
                    self.assertEqual(form['work'].get('inverse_sweeps', 0),
                                     form['transient']+cycle_work)
                    current = word+(base,)
                    horizon = form['transient']+2*len(form['residual_cycle'])+4
                    for elapsed in range(horizon+1):
                        if elapsed >= form['transient']:
                            self.assertEqual(current, eventual_state(form, elapsed))
                        current = forced_inverse_step(current)

    def test_positive_time_convention_and_silent_control(self):
        # tau_0(11)=0, although the next positive I section time is two.
        self.assertEqual(capture_until_latched((1, 1))['clock'], 0)
        after = inverse_sweep((1, 1))
        self.assertEqual(1+capture_until_latched(after)['clock'], 2)
        shielded = (2, 2, 0, 0)
        form = normal_form(shielded)
        self.assertEqual(form['core_width'], 4)
        self.assertEqual(form['transient'], 0)
        for elapsed in (0, 17, 10**50):
            self.assertEqual(eventual_state(form, elapsed)[-1], 1+elapsed)
        self.assertEqual(capture_until_latched(shielded, limit=20)['status'], 'work_limit')
        with self.assertRaises(RuntimeError):
            normal_form(shielded, limit=1)
        for word in ((), (0, 2), (1, -1), (2, 1)):
            with self.assertRaises(ValueError):
                normal_form(word)


if __name__ == '__main__':
    unittest.main()
