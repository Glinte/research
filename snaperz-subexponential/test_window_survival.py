import random
import unittest

from snaperz import states, sweep
from window_survival import DomainLimit, enumerate_window_domain, survival_kernel


class WindowSurvivalTests(unittest.TestCase):
    def test_window_domain_enumeration_matches_the_full_catalan_domain(self):
        rng = random.Random(19047)
        for n in range(1, 8):
            xs = list(states(n))
            for w in range(1, min(n, 4)+1):
                selected = rng.sample(xs, rng.randrange(len(xs)+1))
                tables = [{x[i:i+w] for x in selected} for i in range(n-w+1)]
                expected = {x for x in xs if all(x[i:i+w] in t for i, t in enumerate(tables))}
                actual = enumerate_window_domain(n, w, tables)
                self.assertEqual(set(actual['states']), expected)

    def test_survival_counts_and_escape_times_match_independent_trajectories(self):
        rng = random.Random(4107)
        for n in range(1, 8):
            xs = list(states(n))
            for _ in range(4):
                domain = set(rng.sample(xs, rng.randrange(len(xs)+1)))
                result = survival_kernel(domain)
                eternal = {x for cycle in result['cycles'] for x in cycle}
                for x in domain:
                    seen, current, t = set(), x, 0
                    while current in domain and current not in seen:
                        seen.add(current)
                        current = sweep(current)
                        t += 1
                    self.assertEqual(x in eternal, current in domain)
                for horizon in range(5):
                    literal = 0
                    for x in domain:
                        for _ in range(horizon):
                            x = sweep(x)
                            if x not in domain:
                                break
                        else:
                            literal += 1
                    predicted = len(eternal)+sum(count for t, count in result['escape_histogram'].items()
                                                if t > horizon)
                    self.assertEqual(literal, predicted)
                if result['maximum_escape_witness'] is not None:
                    x = result['maximum_escape_witness']
                    for _ in range(result['maximum_escape_time']):
                        self.assertIn(x, domain)
                        x = sweep(x)
                    self.assertNotIn(x, domain)

    def test_caps_and_noninjective_inputs_give_no_false_completion(self):
        with self.assertRaises(DomainLimit) as error:
            tables = [{(v,) for v in values} for values in
                      ({1, 2, 3, 4}, {0, 1, 2, 3}, {0, 1, 2}, {0, 1})]
            enumerate_window_domain(4, 1, tables, 1)
        self.assertEqual(error.exception.nodes, 2)
        with self.assertRaises(ValueError):
            survival_kernel([(1,), (1,)])
        with self.assertRaises(ValueError):
            survival_kernel([(1,), (2,)], lambda _: (0,))


if __name__ == '__main__':
    unittest.main()
