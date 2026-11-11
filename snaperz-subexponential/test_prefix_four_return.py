import unittest
from collections import Counter

from arithmetic_return_family import Family
from prefix_four_return import algebraic_endpoint, first_return, normalized_return, zero_section_phase
from prefix_four_return_audit import literal_passage, literal_return


class PrefixFourReturnTests(unittest.TestCase):
    def test_first_return_and_formula(self):
        for u in ((), (0,), (1,), (2,), (0, 3, 1), (1, 58, 1), (7, 2, 0, 1), (1,)*12):
            edge = first_return(u)
            self.assertEqual(edge, literal_return(u))
            self.assertEqual((edge['endpoint'], edge['elapsed']), algebraic_endpoint(u))

    def test_phase_and_observation_transport(self):
        for v in ((1,), (2,), (30,), (3, 0, 0), (1, 2, 3, 0), (12, 0, 0, 0, 1)):
            phase = zero_section_phase(v)
            self.assertEqual(literal_passage(phase['source'], phase['elapsed'], Counter()),
                             (phase['endpoint'], phase['terminal_visits']))
            edge = normalized_return(v)
            self.assertEqual((edge['reduced'], edge['elapsed']), Family(7, 5).step(v))
            self.assertEqual(literal_passage(edge['source'], edge['elapsed'], Counter(), zero_section=True),
                             (edge['endpoint'], edge['terminal_visits']))

    def test_binary_mass_work(self):
        for width in (1, 4, 31):
            u = tuple((i+1)*2**1000 for i in range(width))
            work = Counter()
            edge = first_return(u, work)
            self.assertEqual((edge['endpoint'], edge['elapsed']), algebraic_endpoint(u))
            self.assertEqual(edge['head_one_returns'], 4)
            self.assertLessEqual(work['injection_sweeps'], 4*(width+2))
            normalized = normalized_return(u)
            self.assertEqual((normalized['reduced'], normalized['elapsed']), Family(7, 5).step(u))

    def test_guards(self):
        for u in ((-1,), (True,), (1.5,)):
            with self.assertRaises(ValueError):
                first_return(u)
        for v in ((), (0,), (-1,), (True,)):
            with self.assertRaises(ValueError):
                zero_section_phase(v)


if __name__ == '__main__':
    unittest.main()
