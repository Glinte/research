import unittest
from collections import Counter

from nine_prefix_four_audit import reference
from nine_prefix_four_controller import first_core_return
from nine_prefix_four_subtraction import certificate,first_return,source,torus_transport


class NinePrefixSubtractionTests(unittest.TestCase):
    def test_unbounded_certificates(self):
        proof=certificate()
        self.assertEqual(proof['entrance']['symbolic_pre_states'],44)
        self.assertEqual(proof['entrance']['prefix_returns'],11)
        self.assertEqual(proof['left']['prefix_returns'],10)
        self.assertEqual(proof['right']['prefix_returns'],4)

    def test_first_returns_and_tie(self):
        for u,v,b in ((9,9,35),(9,10,35),(10,9,35),(10,12,36),(15,12,51),(20,20,35)):
            answer=first_return(u,v,b)
            self.assertEqual(answer,reference(source(u,v,b),ordinary=True,positive=True))
            self.assertEqual(answer['terminal_visits']%2,int(u>=v))

    def test_enormous_lap_sum(self):
        huge=2**1000
        for u,v in ((huge,huge+1),(huge+1,huge),(huge,huge)):
            work=Counter()
            actual=first_core_return(*source(u,v,35),work)
            self.assertEqual(first_return(u,v,35),actual)
            self.assertGreater(actual['elapsed'].bit_length(),2000)
            self.assertLessEqual(work['explicit_controller_steps'],20)

    def test_torus_and_transported_invariants(self):
        for u,v,b in ((9,10,35),(10,9,35),(9,9,35),(17,9,67),(2**200,2**201+1,35)):
            transport=torus_transport(u,v,b)
            self.assertEqual(transport['modulus'],sum(source(u,v,b))+4-61)
            self.assertEqual(transport['sign'],-1 if u<v else 1)
        self.assertEqual(torus_transport(17,9,67)['gcd'],34)
        B=((-1,1),(1,0))
        C=((1,1),(1,2))
        square=tuple(tuple(sum(B[i][k]*B[k][j] for k in range(2)) for j in range(2)) for i in range(2))
        self.assertEqual(tuple(tuple(sum(square[i][k]*C[k][j] for k in range(2)) for j in range(2)) for i in range(2)),((1,0),(0,1)))

    def test_guards(self):
        for parameters in ((8,10,35),(10,8,35),(10,10,34),(True,10,35),(10,10,35.0)):
            with self.assertRaises(ValueError):first_return(*parameters)


if __name__=='__main__':
    unittest.main()
