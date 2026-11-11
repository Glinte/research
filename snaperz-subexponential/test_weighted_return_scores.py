from fractions import Fraction as Q
from math import lcm
from random import Random
import unittest

from algebraic_membership import Poly, SynthesisLimit
from invariant_score_counter import _EliminationWork, _quadratic_space
from weighted_return_scores import ReturnTable, clock_phase_value, solve_linear, verify


def expanded_loss(table, scores, clocks):
    result = 0
    for i, t in enumerate(table.durations):
        for j in range(t):
            if (i, j) == (table.root, 0):
                continue
            target = (i, j+1) if j+1 < t else (table.image[i], 0)
            result += (clocks[target]-clocks[i, j]-scores[i])**2
    return result


class WeightedReturnScoresTests(unittest.TestCase):
    def test_contraction_matches_independent_physical_minimization(self):
        # Include a root fixed point, a one-pulse root arc, and foreign fixed points.
        for image, durations in (((0, 2, 1), (4, 2, 3)),
                                 ((1, 0, 2), (1, 3, 4)),
                                 ((1, 0, 2), (3, 2, 1))):
            table = ReturnTable(image, durations, (1, 0, 1))
            scores, potentials = (Q(4, 5), Q(-1, 3), 2), (Q(7, 3), -2, Q(5, 7))
            interior = [(i, j) for i, t in enumerate(durations) for j in range(1, t)]
            free = {key: Poly.variable(len(interior), k) for k, key in enumerate(interior)}
            free.update({(i, 0): value for i, value in enumerate(potentials)})
            independent = _quadratic_space(expanded_loss(table, scores, free), _EliminationWork(10000))
            supplied = {(i, j): clock_phase_value(table, scores, potentials, i, j)
                        for i, t in enumerate(durations) for j in range(t)}
            contracted = verify(table, scores, potentials)['clock_loss']
            self.assertEqual(independent['minimum'], contracted)
            self.assertEqual(expanded_loss(table, scores, supplied), contracted)

    def test_exact_signed_score_requires_flooring(self):
        table = ReturnTable((1, 0, 2), (5, 3, 8), (1, 2, 7))
        checked = verify(table, (1, 1, Q(-1, 3)), (0, -3, 0))
        self.assertEqual(checked['clock_loss'], Q(8, 9))
        self.assertEqual(checked['exact']['counts'], {'elapsed': 8, 'observable': 3})
        self.assertEqual(checked['squared_readout']['elapsed'], Q(80, 9))
        self.assertFalse(checked['robust']['canonical_certified'])

    def test_visit_loss_cannot_control_elapsed_error(self):
        magnitude = 10**100
        table = ReturnTable((0, 1), (1, magnitude), (1, 1))
        row = verify(table, (1, Q(1, 2)), (0, 0))
        self.assertEqual(row['clock_loss'], magnitude//4)
        self.assertFalse(row['exact']['certified'])
        self.assertEqual(row['work']['physical_phases_expanded'], 0)
        self.assertEqual(clock_phase_value(table, (1, Q(1, 2)), (0, 0), 1, magnitude-1), 0)

    def test_robust_clock_gain_uses_physical_duration(self):
        table = ReturnTable((1, 0, 2), (467, 467, 467), (1, 2, 1))
        contracted = verify(table, (1, 1, 0), (0, -67, 0))
        unit = verify(table, (1, 1, 0), (0, -67, 0), 'unit')
        # 400^2/467 exceeds the robust budget, whereas 300^2/467 passes.
        self.assertFalse(contracted['robust']['canonical_certified'])
        passed = verify(table, (1, 1, 0), (0, -167, 0))
        self.assertTrue(passed['robust']['canonical_certified'])
        self.assertFalse(passed['exact']['certified'])
        self.assertEqual(passed['robust']['counts'], {'elapsed': 934, 'observable': 3})
        self.assertEqual(passed['robust']['clock_budget'], Q(4203, 16))
        self.assertFalse(unit['robust']['canonical_certified'])

    def test_each_condition_and_strict_boundaries(self):
        table = ReturnTable((1, 0, 2), (1, 1, 1), (1, 1, 1))
        cases = [((0, 0, 0), (0, 0, 0), 'root_normalization'),
                 ((1, 0, 0), (0, 0, 0), 'invariance'),
                 ((1, 1, 1), (0, -1, 0), 'clock_budget')]
        for s, h, flag in cases:
            checked = verify(table, s, h)
            self.assertFalse(checked['exact']['checks'][flag])
            self.assertIsNone(checked['exact']['counts'])
        # A return fixed point is not automatically at least two pulses long.
        row = verify(ReturnTable((0, 1), (1, 1), (1, 1)), (1, Q(3, 4)), (0, 0))
        self.assertEqual(row['booleanity'], Q(9, 256))
        self.assertEqual(row['clock_loss'], Q(9, 16))
        self.assertTrue(row['robust']['checks']['booleanity'])
        self.assertFalse(row['robust']['checks']['clock_isolation'])

    def test_dyadic_factor_and_denominator_bound(self):
        table = ReturnTable((1, 0, 2, 3), (13, 17, 31, 101), (1, 2, 0, 100))
        s, h = (1, 1, Q(-1, 7), Q(2, 3)), (Q(2, 5), -2, Q(1, 3), 4)
        exact, dyadic = (verify(table, s, h, mode)['clock_loss'] for mode in ('exact', 'dyadic'))
        self.assertLessEqual(exact, dyadic)
        self.assertLess(dyadic, 2*exact)
        common = lcm(*(Q(v).denominator for v in (*s, *h)))
        bound = common**2 * 2**(max(table.durations).bit_length()-1)
        self.assertEqual(bound % dyadic.denominator, 0)

    def test_joint_synthesis_and_family_exclusion(self):
        table = ReturnTable((1, 0, 2), (5, 3, 8), (1, 2, 7))
        # Score offset leaves a nonzero foreign score; joint optimum must keep it.
        result = solve_linear(table, ((1,), (1,), (0,)), ((0,), (1,), (0,)),
                              score_offset=(0, 0, Q(1, 3)))
        self.assertEqual(result['status'], 'certified')
        self.assertEqual(result['score_parameters'], [1])
        self.assertEqual(result['clock_parameters'], [-3])
        self.assertEqual(result['minimum_clock_loss'], Q(8, 9))
        excluded = solve_linear(table, ((1,), (0,), (0,)), ((), (), ()))
        self.assertEqual(excluded['reason'], 'no_exact_invariant_normalized_score')
        fixed = solve_linear(table, ((), (), ()), ((), (), ()),
                            score_offset=(1, 1, 0), clock_offset=(0, -3, 0))
        self.assertEqual(fixed['status'], 'certified')

    def test_fixed_near_boolean_score_and_singular_clock_span(self):
        table = ReturnTable((1, 0, 2), (467, 468, 469), (20, 30, 40))
        score = (Q(10001, 10000), Q(9999, 10000), Q(-1, 10000))
        result = solve_linear(table, ((), (), ()), ((0, 1), (1, 1), (0, 1)),
                              score_offset=score, require_invariance=False)
        self.assertEqual(result['status'], 'certified')
        self.assertFalse(result['verification']['exact']['certified'])
        self.assertEqual(result['verification']['robust']['counts'], {'elapsed': 935, 'observable': 50})
        self.assertEqual(result['minimum_clock_loss'], Q(469, 100000000))

    def test_unrestricted_clock_optimum_matches_cycle_balance(self):
        rng = Random(847)
        for trial in range(18):
            size = rng.randrange(2, 9)
            image = list(range(size))
            rng.shuffle(image)
            table = ReturnTable(image, [rng.randrange(1, 12) for _ in image], [0]*size)
            s = [Q(rng.randrange(-3, 5), 3) for _ in image]
            unseen, cycles = set(range(size)), []
            while unseen:
                i, cycle = min(unseen), []
                while i in unseen:
                    unseen.remove(i)
                    cycle.append(i)
                    i = image[i]
                cycles.append(cycle)
            for mode in ('exact', 'dyadic'):
                b = (table.durations if mode == 'exact' else
                     [1 << (t.bit_length()-1) for t in table.durations])
                expected = sum(sum(table.durations[i]*s[i] for i in c)**2/sum(b[i] for i in c)
                               for c in cycles if table.root not in c)
                result = solve_linear(table, [()]*size,
                                      [[int(i == j) for j in range(size)] for i in range(size)],
                                      score_offset=s, normalization=mode, require_invariance=False)
                self.assertEqual(result['minimum_clock_loss'], expected)

    def test_actual_snaperz_sections_include_terminal_visit_weights(self):
        from weighted_return_score_audit import audit_width
        for m in (1, 4):
            row = audit_width(m)
            expected = row['independent_physical_counter']
            counts = row['coordinate_feature_family']['synthesis']['verification']['exact']['counts']
            self.assertEqual(counts['elapsed'], expected['period'])
            self.assertEqual(counts['observable'] % 2, expected['epsilon'])
            self.assertGreater(row['complete_construction_work']['literal_excursion_sweeps'], 400)

    def test_random_permutations_against_direct_root_cycles(self):
        rng, exact_passes, robust_passes = Random(819), 0, 0
        for trial in range(100):
            size = rng.randrange(2, 18)
            image = list(range(size))
            rng.shuffle(image)
            t = [rng.randrange(1, 31) for _ in image]
            q = [rng.randrange(d+1) for d in t]
            root = rng.randrange(size)
            table = ReturnTable(image, t, q, root)
            cycle, i = [root], image[root]
            while i != root:
                cycle.append(i)
                i = image[i]
            expected = {'elapsed': sum(t[i] for i in cycle), 'observable': sum(q[i] for i in cycle)}
            accepted = set(cycle)
            epsilon = Q(1, 10000)
            s = [int(i in accepted) + (epsilon if trial % 2 else 0) for i in range(size)]
            h, remaining = [Q(0)]*size, 0
            for i in reversed(cycle[1:]):
                remaining += t[i]*s[i]
                h[i] = -remaining
            for mode in ('exact', 'dyadic'):
                row = verify(table, s, h, mode)
                if row['exact']['certified']:
                    self.assertEqual(row['exact']['counts'], expected)
                    exact_passes += 1
                if row['robust']['canonical_certified']:
                    self.assertEqual(row['robust']['counts'], expected)
                    robust_passes += 1
        self.assertEqual(exact_passes, 100)
        self.assertEqual(robust_passes, 200)

    def test_invalid_inputs_and_limits_never_certify(self):
        for args in (((0, 0), (1, 1), (1, 1)), ((0,), (0,), (0,)),
                     ((0,), (1,), (2,)), ((False,), (1,), (1,)), ((0,), (1,), (1,), True)):
            with self.assertRaises(ValueError):
                ReturnTable(*args)
        table = ReturnTable((1, 0), (5, 3), (1, 1))
        for s, h, mode in (((1.0, 1), (0, 0), 'exact'), ((1,), (0, 0), 'exact'),
                           ((1, 1), (0, 0), 'invalid')):
            with self.assertRaises(ValueError):
                verify(table, s, h, mode)
        with self.assertRaises(SynthesisLimit):
            solve_linear(table, ((1,), (1,)), ((0,), (1,)), max_parameters=1)
        with self.assertRaises(SynthesisLimit):
            solve_linear(table, ((1,), (1,)), ((0,), (1,)), max_elimination_updates=1)
        with self.assertRaises(ValueError):
            solve_linear(table, ((1,), (1,)), ((0,), (1,)), require_invariance=False)
        with self.assertRaises(ValueError):
            solve_linear(table, ((1,), (1, 2)), ((0,), (1,)))


if __name__ == '__main__':
    unittest.main()
