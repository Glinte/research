from collections import Counter
import unittest

from arithmetic_return_family import (CANONICAL_FAMILIES, Family, exchange,
                                     inverse_sweep, section_return)
from crossing_duality import retiming, retiming_word
from exploratory_leads import end_zero_lift, signed_family_step
from family_reversal import (family_reflection, half_lap_count,
                             normalize_section, section_lift, tail_reflection)
from snaperz import reference_count, states, sweep


def compositions(width, mass):
    if width == 0:
        if mass == 0:
            yield ()
    elif width == 1:
        yield (mass,)
    else:
        for a in range(mass + 1):
            for tail in compositions(width - 1, mass - a):
                yield (a,) + tail


def inject(x):
    return sweep((x[0] + 1,) + x[1:])


def literal_return(family, source, removed, cap=10000, work=None):
    x, elapsed = source, 0
    for steps in range(1, cap + 1):
        x, duration = family.step(x, work)
        elapsed += duration
        if x[0] > removed and not any(x[1:removed + 1]):
            return x, steps, elapsed
    raise TimeoutError('explicit section-return audit cap exhausted')


class FamilyReversalTests(unittest.TestCase):
    def test_general_mass_duality_creation_and_recursion(self):
        self.assertEqual(retiming_word(()), ())
        for width in range(1, 5):
            for mass in range(7):
                for x in compositions(width, mass):
                    work = Counter()
                    dx = retiming_word(x, work)
                    self.assertEqual((len(dx), sum(dx)), (width, mass))
                    self.assertEqual(retiming_word(dx), x)
                    self.assertEqual(retiming_word(inverse_sweep(x)), sweep(dx))
                    self.assertEqual(retiming_word(inject(x)), (dx[0] + 1,) + dx[1:])
                    self.assertEqual(retiming_word((x[0] + 1,) + x[1:]), inject(dx))
                    recursive = (0,) + retiming_word(x[1:])
                    for _ in range(x[0]):
                        recursive = inject(recursive)
                    self.assertEqual(dx, recursive)
                    self.assertEqual(work['inverse_gates'], max(mass - 1, 0) * (width - 1))

    def test_exchange_factorization_and_signed_family_reversal(self):
        parameters = ((0, 0), (0, 3), (2, -3), (-2, 3), (-3, -2),
                      (3, 1), (7, 5), (31, 435))
        for n in range(1, 8):
            for x in states(n):
                b = tail_reflection(x)
                self.assertEqual(tail_reflection(b), x)
                self.assertEqual(exchange(b), retiming(x)['dual'])
                for d, q in parameters:
                    work = Counter()
                    c = family_reflection(x, d, work)
                    self.assertEqual((c[0], family_reflection(c, d)), (x[0], x))
                    fx = signed_family_step(x, d, q)
                    # F C F = C avoids using the new formula as an inverse oracle.
                    self.assertEqual(signed_family_step(family_reflection(fx, d), d, q), c)
                    self.assertEqual(work['inverse_gates'], max(n - x[0] - 1, 0) * max(n - 2, 0))
                    self.assertEqual(work['reflection_tail_gates'], abs(d) * max(n - 2, 0))

    def test_normalized_section_reversal_with_exact_clock(self):
        corrections = set()
        for n in range(1, 5):
            for x in states(n):
                for removed in (1, 2):
                    source = section_lift(x, removed)
                    for family in (Family(3, 1), Family(7, 5), Family(31, 435)):
                        y, steps, elapsed = literal_return(family, source, removed)
                        cy = family_reflection(y, family.d)
                        z, back_steps, back_elapsed = literal_return(family, cy, removed)
                        self.assertEqual(z, family_reflection(source, family.d))
                        self.assertEqual(back_steps, steps)
                        delta = y[0] - source[0]
                        self.assertEqual(back_elapsed, elapsed + delta)
                        self.assertEqual(2 * elapsed + delta, 2 * back_elapsed - delta)
                        nx = normalize_section(source, removed)
                        ny = normalize_section(y, removed)
                        ncy = normalize_section(cy, removed)
                        new_d = family.d + 2 * removed
                        self.assertEqual(ncy, family_reflection(ny, new_d))
                        self.assertEqual(normalize_section(z, removed), family_reflection(nx, new_d))
                        self.assertEqual(elapsed - nx[0] - new_d, back_elapsed - ncy[0] - new_d)
                        corrections.add(delta)
        self.assertTrue({-1, 0, 1} <= corrections)

    def test_clock_symmetry_does_not_repair_failed_endpoint_closure(self):
        result = section_return(Family(31, 435), (2, 0, 1), 1)
        self.assertEqual(result['candidate_q'], 1368)
        self.assertFalse(result['dynamic_exponent_identity'])
        self.assertEqual(result['normalized_output'], (2, 0, 1))
        self.assertEqual(result['candidate_output'], (1, 2, 0))

    def test_padding_commutes_without_changing_parameter_sign(self):
        for n in range(1, 7):
            for x in states(n):
                for amount in (1, 3):
                    for d in (0, 3, -2):
                        self.assertEqual(family_reflection(end_zero_lift(x, amount), d),
                                         end_zero_lift(family_reflection(x, d), amount))

    def test_canonical_half_lap_count_and_short_midpoint(self):
        meetings = set()
        for n in range(3, 36):
            reference = reference_count(n)
            for removed in CANONICAL_FAMILIES:
                if removed >= n:
                    continue
                answer = half_lap_count(n, removed)
                self.assertEqual(answer['status'], 'complete')
                self.assertEqual({k: answer[k] for k in reference}, reference)
                self.assertEqual(answer['executed_family_steps'], (answer['family_period'] + 1) // 2)
                self.assertLessEqual(answer['midpoint_rewind'],
                                     (n - removed + sum(answer['family'])) // 2)
                meetings.add(answer['meeting'])
        self.assertEqual(meetings, {'fixed_edge', 'fixed_vertex'})

    def test_validation_and_explicit_cap(self):
        for x in ((-1, 2), (True,), (1.0,)):
            with self.assertRaises(ValueError):
                retiming_word(x)
        with self.assertRaises(ValueError):
            family_reflection((2, 0), 1.5)
        with self.assertRaises(ValueError):
            normalize_section((1, 1), 1)
        with self.assertRaises(ValueError):
            half_lap_count(16, 16)
        answer = half_lap_count(35, 16, max_steps=1)
        self.assertEqual(answer['status'], 'step_limit')
        self.assertNotIn('period', answer)


if __name__ == '__main__':
    unittest.main()
