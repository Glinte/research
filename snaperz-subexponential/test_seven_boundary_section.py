import unittest

from seven_boundary_section import chart, compile_chart, value
from seven_boundary_section_audit import compiled_return, numeric_return, ordinary_examples, ordinary_return


class BoundarySectionTests(unittest.TestCase):
    def test_ordinary_first_sigma_returns(self):
        for point in ordinary_examples():
            self.assertEqual(compiled_return(point), ordinary_return(point))

    def test_binary_chart_endpoints(self):
        for index in range(3):
            for small in (1 if index == 0 else 0, 3, 7, 59, 63):
                for residue in range(0, 120, 10):
                    _, point = chart(2**1000+7, index, small, residue)
                    for piece in compile_chart(2**1000+7, index, small, residue):
                        for parameter in sorted(set(piece.domain)):
                            source = tuple(value(x, parameter) for x in point)
                            self.assertEqual(piece.apply(parameter), numeric_return(source))

    def test_unbounded_drift_formula(self):
        # c=59 starts just outside the bulk. The first Q return enters it,
        # then the old five-unit drift runs until a drops below 64.
        b, a, c = 66, 10**1000, 59
        q, mass, k = (b+2)//4, b+a+c+4, (a-64)//5+1
        self.assertEqual(compiled_return((b, a, c)),
                         dict(endpoint=(1, 1, b, 1, a-5*k, c+5*k, 1),
                              elapsed=k*(q*(mass+12)+5), terminal_visits=5*q*k,
                              head_one_returns=k*(8*q+2), boundary_returns=k))

    def test_empty_and_invalid_charts(self):
        self.assertEqual(compile_chart(100, 0, 1, 0), ())
        for args in ((0, 0, 1, 0), (100, 0, 0, 0), (100, 3, 1, 0),
                     (100, 1, 64, 0), (100, 1, 0, 120)):
            with self.assertRaises(ValueError):
                compile_chart(*args)


if __name__ == '__main__':
    unittest.main()
