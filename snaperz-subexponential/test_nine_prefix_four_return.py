import unittest

from nine_prefix_four_return_audit import reference,shifted_shear
from nine_prefix_four_return_certificate import certificate,first_return
from nine_prefix_four_subtraction import source


class NinePrefixSourceReturnTests(unittest.TestCase):
    def test_unbounded_source_return_certificate(self):
        proof=certificate()
        self.assertEqual(len(proof.trace),102)
        self.assertEqual(proof.work,dict(native_H_rules=102,native_symbolic_pre_states=408,
                                         symbolic_lap_sums=5,explicit_controller_steps=83))
        self.assertEqual([i for i,row in enumerate(proof.trace,1) if any(row['repetitions'])],[1,35,43,56,64])

    def test_ordinary_first_visit_and_parity(self):
        for u,v,b in ((10,21,39),(10,23,39),(20,31,59),(30,45,79)):
            actual=first_return(u,v,b)
            self.assertEqual(actual,reference(source(u,v,b),ordinary=True))
            self.assertEqual(actual['terminal_visits']%2,((v-u-11)//2)%2)

    def test_large_binary_return(self):
        huge=2**1000
        for U,D,B in ((huge,0,0),(0,huge,0),(0,0,huge),(huge,huge+1,huge)):
            u=10*U+10;v=u+2*D+11;b=20*B+39
            actual=first_return(u,v,b)
            self.assertEqual(actual,reference(source(u,v,b),cap=102))
            self.assertGreater(actual['elapsed'].bit_length(),2000)

    def test_coordinate_shift_and_gcd_limitation(self):
        result=shifted_shear(90,107,39)
        self.assertEqual((result['former_gcd'],result['former_target_gcd']),(6,2))
        self.assertEqual(result['target_pair'],(360,418))

    def test_residue_and_domain_guards(self):
        for point in ((9,21,39),(11,23,39),(10,20,39),(10,19,39),(10,21,35),(10,21,43),(True,21,39)):
            with self.assertRaises(ValueError):first_return(*point)


if __name__=='__main__':
    unittest.main()
