import copy
import unittest

from eroding_prefix import ErasureClassifier
from arithmetic_return_family import inverse_sweep
from recursive_invariant_obstruction import (context_reduction,
                                             leading_one_return,
                                             root_block_composition,
                                             verify_context_reduction)
from snaperz import states, sweep
from template_synthesis import prefix_color


def cycle(seed):
    out, current = [], seed
    while not out or current != seed:
        out.append(current)
        current = sweep(current)
    return out


class RecursiveInvariantTests(unittest.TestCase):
    def test_leading_one_first_return_and_joint_generator_lift(self):
        for m in range(1, 8):
            for lower in states(m):
                current = (1,)+lower
                returned, duration = leading_one_return(lower)
                for time in range(1, duration+1):
                    current = sweep(current)
                    self.assertEqual(current[0] == 1, time == duration)
                self.assertEqual(current, (1,)+returned)
                upper_return, _ = leading_one_return((1,)+lower)
                self.assertEqual(inverse_sweep(upper_return), (1,)+sweep(lower))

    def test_two_generators_are_jointly_transitive(self):
        for n in range(1, 9):
            root = (n,)+(0,)*(n-1)
            reached, pending = {root}, [root]
            while pending:
                state = pending.pop()
                for after in (sweep(state), leading_one_return(state)[0]):
                    if after not in reached:
                        reached.add(after)
                        pending.append(after)
            self.assertEqual(reached, set(states(n)))

    def test_contextual_certificates_on_complete_small_domains(self):
        for n in range(1, 9):
            for state in states(n):
                certificate = context_reduction(state)
                self.assertEqual(verify_context_reduction(certificate), certificate['work'])

    def test_certificate_tampering_is_detected(self):
        original = context_reduction((2, 2, 0, 0))
        for mutate in [lambda c: c['levels'][0].update(sweeps=0),
                       lambda c: c['levels'][0].update(after=(1, 1, 1, 1)),
                       lambda c: c['work'].update(gates=0),
                       lambda c: c.update(target=(4, 0, 0, 0))]:
            changed = copy.deepcopy(original)
            mutate(changed)
            with self.assertRaises(ValueError):
                verify_context_reduction(changed)

    def test_contextual_reduction_does_not_prove_orbit_membership(self):
        noncanonical = (1, 2, 1, 0)
        certificate = context_reduction(noncanonical)
        verify_context_reduction(certificate)
        self.assertEqual(certificate['target'], (1,)*4)
        self.assertNotIn((1,)*4, cycle(noncanonical))

    def test_complete_child_orbit_label_does_not_determine_parent_label(self):
        child_cycle = cycle((3, 0, 0))
        self.assertIn((1, 1, 1), child_cycle)
        self.assertIn((2, 1, 0), child_cycle)
        first, second = (1, 1, 1, 1), (1, 2, 1, 0)
        self.assertNotEqual(prefix_color(first[:3]), prefix_color(second[:3]))
        # The known nonconstant invariant is a positive control: it is
        # permitted precisely because it fails the compositional premise.
        for state in states(6):
            self.assertEqual(prefix_color(state[:3]), prefix_color(sweep(state)[:3]))

    def test_erodible_domain_is_not_closed_under_the_left_deletion(self):
        classifier = ErasureClassifier()
        self.assertEqual(classifier.classify((1, 1, 2, 1, 0)), (0, 8))
        self.assertEqual(classifier.classify((1, 2, 1, 0)), (4, None))

    def test_left_and_right_invariant_closures(self):
        classifier = ErasureClassifier()
        left = right = {()}
        for n in range(1, 9):
            domains = []
            for seeds in [{(1,)+x for x in left}, {x+(1,) for x in right}]:
                pending, reached = list(seeds), set(seeds)
                while pending:
                    after = sweep(pending.pop())
                    if after not in reached:
                        reached.add(after)
                        pending.append(after)
                domains.append(reached)
            left, right = domains
            all_states = set(states(n))
            self.assertEqual(left, all_states)
            self.assertEqual(right, {x for x in all_states if classifier.classify(x)[0] == 0})
            self.assertGreaterEqual(len(right), 2**(n-1))

    def test_root_block_section_misses_an_erodible_cycle(self):
        seed = (1, 1, 2, 0, 1, 1, 3, 0, 2, 0, 0)
        orbit = cycle(seed)
        self.assertEqual(len(orbit), 36)
        self.assertTrue(all(root_block_composition(x) is None for x in orbit))
        self.assertEqual(ErasureClassifier().classify(seed), (0, 44))
        self.assertEqual(root_block_composition((3, 0, 0, 1, 2, 0)), (3, 1, 2))

    def test_invalid_inputs(self):
        for state in [(), (0,), (1, 0), (0, 2)]:
            with self.assertRaises(ValueError):
                context_reduction(state)
        for state in [(0,), (2,), (1, 2, 1, 0), (True,)]:
            self.assertIsNone(root_block_composition(state))


if __name__ == '__main__':
    unittest.main()
