from itertools import product
import json
from pathlib import Path
import unittest

from arithmetic_return_family import inverse_sweep
from physical_power_rank import (audit_width, dyadic_parameters, is_catalan,
                                 local_inverse, source, verify, witness)


class PhysicalPowerRankTests(unittest.TestCase):
    def test_local_rule_on_arbitrary_small_occupancies(self):
        for width in range(7):
            for state in product(range(4), repeat=width):
                self.assertEqual(local_inverse(state), inverse_sweep(state))

    def test_independent_powers_and_all_crosses(self):
        for r in range(1, 6):
            for power, padding in ((6*r+1, 0), (6*r+2, 3), (8*r+5, 1)):
                row = audit_width(r, power, padding)
                self.assertEqual(row['identity_submatrix_size'], 2**r)
                self.assertEqual(row['cross_pairs_checked'], 4**r)

    def test_data_transport_with_padding_and_dyadic_powers(self):
        for width in (64, 65, 127, 128, 256, 1000):
            r, power, padding = dyadic_parameters(width)
            row = witness((0, 1)*(r//2)+(0,)*(r % 2), power, padding)
            self.assertEqual(row['width'], width)
            self.assertEqual(power & (power-1), 0)
            self.assertGreaterEqual(r, width/74-2)
            self.assertTrue(is_catalan(row['source']))
            self.assertTrue(is_catalan(row['target']))
            verify(row)

    def test_saved_rank_certificates_and_validation(self):
        saved = json.loads((Path(__file__).with_name('results')/'physical-power-rank.json').read_text())
        self.assertEqual(audit_width(2), saved['controls'][1])
        for row in saved['large_single_witnesses']:
            self.assertEqual(row['target'][row['cut']:row['cut']+2*len(row['bits'])], row['data'])
            self.assertEqual(int(row['proved_rank_bound']), 1 << len(row['bits']))
        for args in (((),), ((2,),), ((0,), 6), ((0,), None, -1)):
            with self.assertRaises(ValueError):
                source(*args)


if __name__ == '__main__':
    unittest.main()
