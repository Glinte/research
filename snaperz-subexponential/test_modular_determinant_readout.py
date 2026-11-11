from itertools import product
from random import Random
import unittest

from even_peak_contraction import lift, step
from modular_determinant_readout import (
    Jet, LocalRing, ReadoutLimit, determinant, double_and_contract, extract,
    matrix_oracle, ring_for_bound,
)
from snaperz import reference_count, states, sweep


def factor_oracle(cycles):
    def evaluate(z):
        f = g = Jet.constant(z.ring, 1)
        for length, sign, multiplicity in cycles:
            power = z**length
            f = f*(1-sign*power)**multiplicity
            g = g*(1-sign*(-1)**length*power)**multiplicity
        return f, g
    return evaluate


def root_lap(image, signs, root):
    current, period, sign = root, 0, 1
    while not period or current != root:
        sign *= signs[current]
        current = image[current]
        period += 1
    return period, sign


def literal_determinant(image, signs, z, root_to_delete=None):
    indices = [i for i in range(len(image)) if i != root_to_delete]
    if not indices:
        return Jet.constant(z.ring, 1)
    renumber = {j: i for i, j in enumerate(indices)}
    a = [[Jet.constant(z.ring, int(i == j)) for j in indices] for i in indices]
    for j in indices:
        if image[j] in renumber:
            a[renumber[image[j]]][renumber[j]] -= signs[j]*z
    return determinant(a, {'dual_entry_updates': 0})


class ModularDeterminantReadoutTests(unittest.TestCase):
    def test_explicit_binomial_fields_and_newton_inverses(self):
        ring = LocalRing(2, 1)
        for a in product(range(5), repeat=2):
            if any(a):
                self.assertEqual(ring.mul(a, ring.inverse(a)), ring.one)
        rng = Random(82)
        for d in (1, 2, 4, 8):
            for k in (1, 3, 7):
                ring = LocalRing(d, k)
                for _ in range(10):
                    a = tuple(rng.randrange(ring.modulus) for _ in range(d))
                    if ring.unit(a):
                        self.assertEqual(ring.mul(a, ring.inverse(a)), ring.one)
                if d > 1:
                    u = (0, 1)+(0,)*(d-2)
                    self.assertEqual(ring.power(u, d), ring.constant(2))
        with self.assertRaises(ZeroDivisionError):
            LocalRing(4, 3).inverse((5, 10, 0, 0))

    def test_dual_number_arithmetic_preserves_formal_derivatives(self):
        ring = LocalRing(4, 5)
        z = Jet(ring, (2, 1, 0, 0), ring.one)
        value = (1-3*z**17)**9
        expected = -459*z**16*(1-3*z**17)**8
        self.assertEqual(value.derivative, expected.value)
        reciprocal = z.inverse()
        self.assertEqual((reciprocal*z).value, ring.one)
        self.assertEqual((reciprocal*z).derivative, ring.zero)

    def test_lengths_divisible_by_residue_characteristic(self):
        for ell in (1, 5, 25, 125, 1001):
            for sign in (-1, 1):
                result = extract(factor_oracle([(ell, sign, 1), (2, 1, 50)]), ell+100)
                self.assertEqual(result['odd_cycle_length'], ell)
                self.assertEqual(result['cycle_sign'], sign)

    def test_large_common_zero_does_not_require_taylor_precision(self):
        ell, multiplicity = 5*((1 << 31)+1), 1 << 40
        result = extract(factor_oracle([(ell, -1, 1), (2, 1, multiplicity)]), ell+2*multiplicity)
        self.assertEqual(result['odd_cycle_length'], ell)
        self.assertEqual(result['cycle_sign'], -1)
        self.assertLess(result['work']['five_adic_precision'], 32)
        self.assertLess(result['work']['element_bits_bound'], 3000)

    def test_derivative_separates_equal_modular_values(self):
        ring = LocalRing(1, 2)
        z = Jet(ring, ring.constant(2), ring.one)
        ratios = [(1-z**ell)/(1+z**ell) for ell in (1, 21)]
        self.assertEqual(ratios[0].value, ratios[1].value)
        self.assertNotEqual(ratios[0].derivative, ratios[1].derivative)
        for ell, ratio in zip((1, 21), ratios):
            denominator = ring.sub(ring.one, ring.mul(ratio.value, ratio.value))
            recovered = ring.mul(ring.constant(-4),
                                 ring.mul(ratio.derivative, ring.inverse(denominator)))
            self.assertEqual(recovered, ring.constant(ell))

    def test_arbitrary_signed_permutations_after_doubling(self):
        rng = Random(83)
        for _ in range(32):
            size = rng.randrange(1, 12)
            image = list(range(size))
            rng.shuffle(image)
            signs = [rng.choice((-1, 1)) for _ in image]
            root = rng.randrange(size)
            p, sign = root_lap(image, signs, root)
            lifted, lifted_signs, labels = double_and_contract(image, signs, root)
            self.assertEqual(len(labels), 2*size-1)
            self.assertEqual(len(set(lifted)), len(lifted))
            oracle, work = matrix_oracle(lifted, lifted_signs)
            result = extract(oracle, len(lifted))
            self.assertEqual(result['odd_cycle_length'], 2*p-1)
            self.assertEqual(result['cycle_sign'], sign)
            self.assertGreater(work['matrix_entries_constructed'], 0)

    def test_schur_identities_in_values_and_derivatives(self):
        rng, checked = Random(84), 0
        for size in range(1, 9):
            image = list(range(size))
            rng.shuffle(image)
            signs = [rng.choice((-1, 1)) for _ in image]
            root = size//2
            lifted, lifted_signs, _ = double_and_contract(image, signs, root)
            oracle, _ = matrix_oracle(lifted, lifted_signs)
            ring = ring_for_bound(2*size)
            for _ in range(12):
                point = tuple(rng.randrange(5) for _ in range(ring.degree))
                if not ring.unit(point):
                    continue
                z = Jet(ring, point, ring.one)
                pair = oracle(z)
                a = literal_determinant(image, signs, z*z)
                d = literal_determinant(image, signs, z*z, root)
                if pair is None or a is None or d is None:
                    continue
                f, g = pair
                self.assertEqual(z*f, a-(1-z)*d)
                self.assertEqual(z*g, (1+z)*d-a)
                quotient, resolvent = f/g, d/a
                self.assertEqual(quotient, (1-(1-z)*resolvent)/((1+z)*resolvent-1))
                self.assertEqual(resolvent, (1+quotient)/((1-z)+(1+z)*quotient))
                checked += 1
                break
        self.assertEqual(checked, 8)

    def test_original_snaperz_including_odd_widths(self):
        for n in range(2, 6):
            domain = list(states(n))
            indices = {x: i for i, x in enumerate(domain)}
            image = [indices[sweep(x)] for x in domain]
            signs = [(-1)**x[-1] for x in domain]
            root = indices[(n,)+(0,)*(n-1)]
            lifted, lifted_signs, _ = double_and_contract(image, signs, root)
            oracle, _ = matrix_oracle(lifted, lifted_signs)
            result = extract(oracle, len(lifted))
            expected = reference_count(n)
            self.assertEqual((result['odd_cycle_length']+1)//2, expected['period'])
            self.assertEqual(int(result['cycle_sign'] == -1), expected['epsilon'])

    def test_even_contracted_matrix_uses_the_same_readout(self):
        for n in (2, 4, 6, 8):
            domain = [x for x in states(n-1) if lift(x) is not None]
            indices = {x: i for i, x in enumerate(domain)}
            transitions = [step(x) for x in domain]
            oracle, _ = matrix_oracle([indices[y] for y, _, _ in transitions],
                                      [(-1)**q for _, _, q in transitions])
            result = extract(oracle, len(domain))
            expected = reference_count(n)
            self.assertEqual(result['odd_cycle_length']+1, expected['period'])
            self.assertEqual(int(result['cycle_sign'] == -1), expected['epsilon'])

    def test_next_deletion_has_a_growing_root_fibre(self):
        from modular_determinant_audit import growing_root_fibre
        for m in (3, 5, 7, 31, 101):
            row = growing_root_fibre(m)
            self.assertEqual(row['distinct_children'], m)
            self.assertEqual(row['orbit_sweeps'], 0)

    def test_nonunits_and_resource_caps_remain_inconclusive(self):
        oracle, _ = matrix_oracle((1, 0), (1, 1))
        ring = LocalRing(2, 3)
        self.assertIsNone(oracle(Jet(ring, ring.one, ring.one)))
        result = extract(lambda z: (Jet.constant(z.ring, 0), Jet.constant(z.ring, 0)),
                         3, max_attempts=2)
        self.assertEqual(result['status'], 'evaluation_point_budget')
        self.assertNotIn('odd_cycle_length', result)
        with self.assertRaises(ReadoutLimit):
            ring_for_bound(1000, max_degree=2)
        with self.assertRaises(ReadoutLimit):
            matrix_oracle((1, 0), (1, 1), max_states=1)
        with self.assertRaises(ValueError):
            extract(lambda z: (1+z**2, 1-z**2), 3)
        with self.assertRaises(ValueError):
            double_and_contract((0, 0), (1, 1))


if __name__ == '__main__':
    unittest.main()
