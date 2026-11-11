from collections import Counter
from itertools import product
import unittest

from five_cell_audit import reference_sweep
from seven_boundary_numeric import first_return
from seven_boundary_thin_transfer import certificate, transfer


class ExtendedThinTests(unittest.TestCase):
    def test_unbounded_certificate(self):
        proofs = certificate()
        self.assertEqual(len(proofs), 4)
        self.assertEqual(sum(p['final_boxes'] for p in proofs), 60)
        self.assertEqual(sum(p['symbolic_pre_states'] for p in proofs), 148)

    def test_ordinary_first_q_passages(self):
        for u, a, d in product((3, 4, 7, 15), range(2, 9), (2, 3, 9)):
            result = transfer(u, a, d)
            state, visits, returns = (1, 1, u, 1, a, 2, d), 0, 0
            for _ in range(result['elapsed']):
                self.assertFalse(state[0] == state[1] == state[3] == state[6] == 1)
                visits += state[-1] == 1
                state = reference_sweep(state, Counter())
                returns += state[0] == 1
            self.assertEqual(result, dict(endpoint=state, elapsed=result['elapsed'],
                                          terminal_visits=visits, head_one_returns=returns))

    def test_previously_unbounded_queue_case(self):
        point = (12, 0, 10**30)
        work = Counter()
        result = first_return(*point, work, thin_lower=2)
        self.assertGreater(work['thin_jumps'], 0)
        self.assertLess(work['operations'], 2048)
        self.assertGreater(result['elapsed'], 10**30)

    def test_guards(self):
        for args in ((2, 2, 2), (3, 1, 2), (3, 2, 1), (True, 2, 2)):
            with self.assertRaises(ValueError):
                transfer(*args)
        with self.assertRaises(ValueError):
            first_return(12, 0, 40, thin_lower=1)


if __name__ == '__main__':
    unittest.main()
