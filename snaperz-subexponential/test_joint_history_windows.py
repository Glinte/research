import random
import unittest
from itertools import product

from joint_history_windows import (
    JointProjectionLimit, history_patches, joint_closure, joint_projection,
)
from snaperz import states, sweep
from temporal_window_filters import temporal_projection
from window_support_closure import invariant_closure, sweep_projection


def literal(n, w, h, tables):
    accepted, image = [], [set() for _ in tables]
    for x in states(n):
        if all(word in table for word, table in zip(history_patches(x, w, h), tables)):
            accepted.append(x)
            for table, word in zip(image, history_patches(sweep(x), w, h)):
                table.add(word)
    return accepted, image


class JointHistoryTests(unittest.TestCase):
    def test_exact_projection_and_counts_against_literal_dynamics(self):
        rng = random.Random(15021)
        for n in range(1, 7):
            xs = list(states(n))
            for w in range(1, min(n, 3)+1):
                for h in (0, 1, 2, 3):
                    for _ in range(2):
                        selected = rng.sample(xs, rng.randrange(len(xs)+1))
                        tables = [set() for _ in range(n-w+1)]
                        for x in selected:
                            for table, word in zip(tables, history_patches(x, w, h)):
                                table.add(word)
                        for table in tables:
                            table.add(tuple(tuple(rng.randrange(n+1) for _ in range(h+1))
                                            for _ in range(w)))
                        accepted, image = literal(n, w, h, tables)
                        result = joint_projection(n, w, h, tables)
                        self.assertEqual(result['states'], len(accepted))
                        self.assertEqual(result['terminal_states'], sum(x[-1] for x in accepted))
                        self.assertEqual(result['image_tables'], image)

    def test_zero_history_reproduces_static_projection_and_closure(self):
        for n in range(1, 8):
            for w in range(1, min(n, 4)+1):
                old = invariant_closure(n, w)
                tables = [{tuple((v,) for v in word) for word in table} for table in old['tables']]
                result = joint_projection(n, w, 0, tables)
                expected = sweep_projection(n, w, old['tables'])
                self.assertEqual(result['states'], expected['states'])
                self.assertEqual(result['terminal_states'], expected['terminal_states'])
                new = joint_closure(n, w, 0)
                self.assertEqual(new['tables'], tables)
                self.assertEqual(new['states'], old['states'])

    def test_independent_time_filters_embed_in_joint_history_tables(self):
        for n in range(2, 7):
            xs = [(n,)+(0,)*(n-1), (1,)*n]
            for w in (1, 2):
                separate = [{x[i:i+w] for x in xs} for i in range(n-w+1)]
                for h in (1, 2):
                    joint = [{tuple(zip(*rows)) for rows in product(table, repeat=h+1)}
                             for table in separate]
                    expected = temporal_projection(n, w, h, separate)
                    actual = joint_projection(n, w, h, joint)
                    self.assertEqual(actual['states'], expected['states'])
                    self.assertEqual(actual['terminal_states'], expected['terminal_states'])

    def test_closure_is_invariant_and_contains_root(self):
        for n in range(2, 8):
            for w, h in ((1, 1), (1, 3), (2, 1), (3, 2)):
                if w > n:
                    continue
                result = joint_closure(n, w, h)
                accepted, _ = literal(n, w, h, result['tables'])
                self.assertIn((n,)+(0,)*(n-1), accepted)
                self.assertEqual(set(map(sweep, accepted)), set(accepted))
                self.assertEqual(result['states'], len(accepted))

    def test_final_carrier_checks_remove_locally_consistent_incomplete_diagrams(self):
        x, y = (1, 1, 1), (2, 0, 0)  # true sweep output is (2,0,1)
        tables = [{((a, b),)} for a, b in zip(x, y)]
        result = joint_projection(3, 1, 1, tables)
        self.assertGreater(result['dag_edges'], 0)
        self.assertEqual(result['states'], 0)
        self.assertEqual(result['terminal_states'], 0)
        self.assertEqual(result['image_tables'], [set(), set(), set()])

    def test_failed_candidates_count_toward_caps_and_thresholds_are_distinct(self):
        tables = [{word} for word in history_patches((4, 0, 0, 0), 1, 2)]
        with self.assertRaises(JointProjectionLimit) as error:
            joint_projection(4, 1, 2, tables, work_cap=2)
        self.assertEqual(error.exception.candidates+error.exception.gates, 3)
        self.assertEqual(joint_closure(8, 1, 2, work_cap=5)['status'], 'incomplete')
        self.assertEqual(joint_closure(8, 1, 2, round_cap=1)['status'], 'incomplete')
        self.assertEqual(joint_closure(8, 1, 2, stop_above=1)['status'], 'domain_threshold')
        with self.assertRaises(ValueError):
            joint_closure(8, 1, -1)


if __name__ == '__main__':
    unittest.main()
