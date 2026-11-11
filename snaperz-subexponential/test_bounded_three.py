import unittest
from collections import Counter
from itertools import accumulate

from snaperz import states, sweep
from bounded_three import (TAIL_CYCLES, NormalForm, recognize, advance,
                           shield_block, shield_count, cycle_counts)


class BoundedThreeTests(unittest.TestCase):
    def test_primitive_blocks(self):
        for width in range(4, 501):
            for phase in range(3):
                x = shield_block(width, phase)
                self.assertEqual(sweep(x), shield_block(width, phase+1))
                self.assertEqual(x[-1], 0)
                heights = [s-i for i, s in enumerate(accumulate(x), 1)]
                self.assertTrue(all(h >= 0 for h in heights))
                self.assertTrue(all(h > 0 for h in heights[2:-1]))
                self.assertEqual(heights[-1], 0)
                form = recognize(x)
                self.assertEqual(form.shields, ((width, phase),))
                self.assertEqual(form.period, 3)

    def test_tail_cycles(self):
        self.assertEqual(sum(map(len, TAIL_CYCLES.values())), 19)
        for width, cycle in TAIL_CYCLES.items():
            for phase, x in enumerate(cycle):
                self.assertEqual(sweep(x), cycle[(phase+1) % len(cycle)])
                form = recognize(x)
                self.assertEqual(form, NormalForm((), width, phase))
                self.assertEqual(form.period, len(cycle))
                for duration in range(32):
                    expected = sum(cycle[(phase+t) % len(cycle)][-1]
                                   for t in range(duration)) if width else 0
                    self.assertEqual(form.terminal_visits(duration), expected)

    def test_complete_cycles(self):
        for width in range(1, 11):
            seen, counts = set(), Counter()
            for x in states(width):
                if x in seen:
                    continue
                orbit, y = [], x
                while y not in seen:
                    seen.add(y)
                    orbit.append(y)
                    y = sweep(y)
                self.assertEqual(y, x)
                bounded = all(max(z) <= 3 for z in orbit)
                if bounded:
                    counts[len(orbit)] += 1
                for z in orbit:
                    form = recognize(z)
                    self.assertEqual(form is not None, bounded, z)
                    if form:
                        self.assertEqual(form.period, len(orbit))
                        self.assertEqual(form.state_at(0), z)
                        self.assertEqual(form.state_at(1), sweep(z))
            result = cycle_counts(width)
            self.assertEqual(result['cycles'], {p: counts[p] for p in result['cycles']})
            self.assertEqual(result['states'], sum(p*c for p, c in counts.items()))

    def test_large_power_and_visit_composition(self):
        form = NormalForm(((403, 2), (4, 1), (67, 0), (521, 2)), 5, 3)
        x = form.state_at(0)
        self.assertEqual(recognize(x), form)
        trace, y = [], x
        for _ in range(form.period):
            trace.append(y)
            y = sweep(y)
        self.assertEqual(y, x)
        duration = 10**100+1234567
        result = advance(x, duration)
        full, rest = divmod(duration, len(trace))
        visits = full*sum(y[-1] for y in trace)+sum(y[-1] for y in trace[:rest])
        self.assertEqual(result['endpoint'], trace[rest])
        self.assertEqual(result['terminal_visits'], visits)
        self.assertEqual(result['terminal_parity'], visits % 2)
        self.assertEqual(result['literal_sweeps'], 0)
        self.assertEqual(form.state_at(-1), trace[-1])
        first = advance(x, duration//2)
        second = advance(first['endpoint'], duration-duration//2)
        self.assertEqual(second['endpoint'], result['endpoint'])
        self.assertEqual(first['terminal_visits']+second['terminal_visits'], visits)

    def test_current_cap_is_insufficient(self):
        x = (3, 1, 0, 1, 1, 0)
        self.assertIsNone(recognize(x))
        for _ in range(15):
            self.assertLessEqual(max(x), 3)
            x = sweep(x)
        self.assertGreater(max(x), 3)

    def test_rational_counts_against_recurrence(self):
        q = [1, 0, 0, 0]
        for n in range(4, 1001):
            q.append(q[-1]+3*q[n-4])
        for n in range(1001):
            self.assertEqual(shield_count(n), q[n])
        for n in (0, 1, 17, 1000):
            result = cycle_counts(n)
            total = sum(a*q[n-i] for i, a in enumerate((1, 1, 2, 5, 5, 5)) if i <= n)
            self.assertEqual(result['states'], total)
        work = {}
        self.assertEqual(shield_count(1000, work), q[1000])
        self.assertLessEqual(work['polynomial_products'], 2*(1000).bit_length())
        self.assertEqual(work['integer_products'], 19*work['polynomial_products'])

    def test_invalid_inputs_and_empty_state(self):
        for x in ((0, 1), (-1, 2), (True,), (2, 2, 0)):
            with self.assertRaises(ValueError):
                recognize(x)
        for x, t in (((1,), -1), ((1,), True), ((4, 0, 0, 0), 3)):
            with self.assertRaises(ValueError):
                advance(x, t)
        for width in (-1, True, 1.0):
            with self.assertRaises(ValueError):
                cycle_counts(width)
        self.assertEqual(advance((), 10**30)['endpoint'], ())
        self.assertEqual(advance((), 10**30)['terminal_visits'], 0)
        self.assertEqual(cycle_counts(0)['states'], 1)
        self.assertEqual(sum(cycle_counts(0)['cycles'].values()), 0)


if __name__ == '__main__':
    unittest.main()
