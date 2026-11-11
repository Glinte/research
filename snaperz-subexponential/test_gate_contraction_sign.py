import unittest

from snaperz import catalan_number,states
from gate_contraction_sign import (cycle_parities, local_gate_inventory,
                                  sweep_sign, terminal_signed_determinant)
from gate_contraction_audit import gate_audit,sweep_audit


class GateContractionTests(unittest.TestCase):
    def test_every_positive_expansion_is_catalan(self):
        for m in range(1,8):
            upper = set(states(m+1))
            for y in states(m):
                for i,c in enumerate(y):
                    for a in range(1,c+2):
                        x = y[:i]+(a,c+1-a)+y[i+1:]
                        self.assertIn(x,upper)
                        self.assertEqual(x[:i]+(x[i]+x[i+1]-1,)+x[i+2:],y)

    def test_exact_local_inventories(self):
        for n in range(1,9):
            gate_audit(n)

    def test_whole_sweep_parities(self):
        for n in range(1,9):
            sweep_audit(n)

    def test_large_width_formulas(self):
        for n in range(1,101):
            exponent = (n-1)*catalan_number(n-1)
            self.assertEqual(sweep_sign(n),(-1)**exponent)
            self.assertEqual(cycle_parities(n)['all_cycles'],(catalan_number(n)+exponent)%2)
            data = local_gate_inventory(n)
            self.assertEqual(data['zero_left_fixed']+sum(k*v for k,v in data['positive_cycles'].items()),
                             data['gate_state_pairs'])
        n = 2**100
        self.assertEqual(sweep_sign(n),-1)
        self.assertEqual(sweep_sign(n+1),1)
        self.assertEqual(cycle_parities(n-1)['all_cycles'],1)
        self.assertEqual(terminal_signed_determinant(n),1)

    def test_width_one_and_invalid_inputs(self):
        self.assertEqual(sweep_sign(1),1)
        self.assertEqual(terminal_signed_determinant(1),-1)
        self.assertEqual(cycle_parities(1),dict(all_cycles=1,even_length_cycles=0,odd_terminal_count_cycles=1))
        for n in (0,-1,1.5,True):
            with self.assertRaises(ValueError):
                sweep_sign(n)


if __name__ == '__main__':
    unittest.main()
