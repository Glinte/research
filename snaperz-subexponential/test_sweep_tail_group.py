from collections import defaultdict
import unittest

from gate_group import gate_power, least_block, validate_state
from snaperz import states, sweep
from sweep_tail_group import (block_witness, first_gate_fibre, leading_one_lift,
                              prime_support_certificate, tail_sweep, zero_second_lift)


def literal_gate(state, i):
    state = list(state)
    if state[i] == 1:
        state[i], state[i + 1] = state[i + 1] + 1, 0
    elif state[i] >= 2:
        state[i] -= 1
        state[i + 1] += 1
    return tuple(state)


def literal_tail(state):
    for i in range(1, len(state) - 1):
        state = literal_gate(state, i)
    return state


class SweepTailGroupTests(unittest.TestCase):
    def test_first_gate_fibres_and_lifted_actions(self):
        for n in range(2, 9):
            fibres = defaultdict(set)
            for x in states(n):
                fibres[first_gate_fibre(x)].add(x)
                self.assertEqual(tail_sweep(x), literal_tail(x))
                self.assertEqual(sweep(x), tail_sweep(literal_gate(x, 0)))
            self.assertEqual(set(fibres), set(states(n - 1)))
            for y, fibre in fibres.items():
                lifted = leading_one_lift(y)
                x = lifted
                seen = set()
                while x not in seen:
                    seen.add(x)
                    x = literal_gate(x, 0)
                self.assertEqual(x, lifted)
                self.assertEqual(seen, fibre)
                self.assertEqual(tail_sweep(lifted), leading_one_lift(sweep(y)))
                self.assertEqual(tail_sweep(zero_second_lift(y)),
                                 zero_second_lift(tail_sweep(y)))

    def test_independent_joint_transitivity_and_primitivity(self):
        for n in range(2, 8):
            domain = tuple(states(n))
            index = {x: i for i, x in enumerate(domain)}
            generators = tuple(tuple(index[f(x)] for x in domain)
                               for f in (sweep, literal_tail))
            root = index[(n,) + (0,) * (n - 1)]
            seen, pending = {root}, [root]
            while pending:
                x = pending.pop()
                for g in generators:
                    if g[x] not in seen:
                        seen.add(g[x])
                        pending.append(g[x])
            self.assertEqual(len(seen), len(domain))
            for other in range(len(domain)):
                if other != root:
                    block, _ = least_block(generators, root, other)
                    self.assertEqual(len(block), len(domain))
        # A transitive but imprimitive control detects an always-full check.
        self.assertEqual(least_block(((1, 2, 3, 0),), 0, 2)[0], (0, 2))

    def test_composite_block_witnesses(self):
        for n in range(4, 81):
            for k in range(2, n):
                if n % k:
                    continue
                certificate = block_witness(n, k)
                x = (n,) + (0,) * (n - 1)
                for _ in range(k):
                    x = literal_gate(x, 0)
                for _ in range(k - 1):
                    x = literal_tail(x)
                self.assertEqual(x, certificate['state'])
                validate_state(x)
                length = x[0] + x[1]
                self.assertEqual(length, certificate['first_gate_cycle_length'])
                self.assertNotEqual(length % k, 0)

    def test_isolated_prime_support_against_cycle_tables(self):
        for n in range(5, 10):
            certificate = prime_support_certificate(n)
            exponent, prime = certificate['first_gate_exponent'], certificate['prime']
            domain = set(states(n))
            moved = 0
            while domain:
                start = next(iter(domain))
                cycle, x = [], start
                while x in domain:
                    cycle.append(x)
                    domain.remove(x)
                    x = literal_gate(x, 0)
                self.assertEqual(x, start)
                for i, x in enumerate(cycle):
                    after = gate_power(x, 0, exponent)
                    self.assertEqual(after, cycle[(i + exponent) % len(cycle)])
                    self.assertEqual(after != x, x[0] + x[1] == prime)
                    moved += after != x
            self.assertGreater(moved, 0)
            self.assertLessEqual(moved, certificate['support_upper_bound'])

    def test_arithmetic_certificates_do_not_overclaim(self):
        for n in (5, 7, 11, 12, 21, 32, 35, 50, 69, 128, 1000):
            row = prime_support_certificate(n)
            self.assertTrue(row['alternating_containment_certified'])
            self.assertEqual(row['linear_dimension_at_least'], row['catalan_states'] - 1)
            self.assertEqual(row['first_gate_exponent'] % row['prime'], 1)
            self.assertTrue(all(row['first_gate_exponent'] % i == 0
                                for i in range(1, n + 1) if i != row['prime']))
        for n in (6, 8, 9, 10, 16):
            row = prime_support_certificate(n)
            self.assertFalse(row['alternating_containment_certified'])
            self.assertIsNone(row['linear_dimension_at_least'])
        for n in (False, 0, 4, 4097):
            with self.assertRaises(ValueError):
                prime_support_certificate(n)
        for n, k in ((7, 2), (8, 1), (8, 8)):
            with self.assertRaises(ValueError):
                block_witness(n, k)


if __name__ == '__main__':
    unittest.main()
