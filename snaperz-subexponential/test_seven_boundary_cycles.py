from collections import Counter
import unittest

from five_cell_audit import reference_sweep
from seven_boundary_certificate import verify_certificate
from seven_boundary_cycles import (boundary_cycle, boundary_return, boundary_state,
                                   count_channel_cycle, follow_to_boundary)


def on_boundary(state):
    return state[0] == state[1] == state[3] == state[6] == 1


def replay(source, stop, cap=100000):
    state, elapsed, visits, returns = source, 0, 0, 0
    work = Counter()
    while elapsed == 0 or not stop(state):
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        if elapsed > cap:
            raise AssertionError('independent ordinary replay cap')
    return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)


class SevenBoundaryTests(unittest.TestCase):
    def test_unbounded_certificate(self):
        rows = verify_certificate()
        self.assertEqual([row['final_boxes'] for row in rows], [36, 36, 72, 72, 6, 5, 6, 1])

    def test_independent_positive_boundary_returns(self):
        for q in range(5, 8):
            for a in range(2, 15):
                for c in range(4, 11):
                    if a in (4, 5, 6) or (a == 2 and c == 4):
                        continue
                    source = boundary_state(q, a, c)
                    self.assertEqual(boundary_return(q, a, c), replay(source, on_boundary))

    def test_independent_W_entrances(self):
        for q in range(5, 9):
            for b in range(12, 21):
                for e in range(2, 7):
                    source = (1, 1, b, 4, 3, 4 * q, e)
                    self.assertEqual(follow_to_boundary(q, b, e), replay(source, on_boundary))

    def test_independent_primitive_cycles(self):
        claims = [boundary_cycle(q, s, branch) for q in range(5, 9)
                  for s in range(8) for branch in (2, 3)]
        claims += [count_channel_cycle(q, a) for q in range(5, 9) for a in range(20, 56, 5)]
        for claim in claims:
            source = claim['source']
            actual = replay(source, lambda state: state == source)
            self.assertEqual(actual['elapsed'], claim['period'])
            self.assertEqual(actual['terminal_visits'], claim['terminal_visits'])
            self.assertEqual(actual['head_one_returns'], claim['head_one_returns'])

    def test_boundary_map_is_one_cycle(self):
        for q in (5, 6, 19):
            for s in range(13):
                for branch in (2, 3):
                    claim = boundary_cycle(q, s, branch)
                    clock = visits = 0
                    for j in range(s + 1):
                        a, c = branch + 5 * j, 7 - branch + 5 * (s - j)
                        result = boundary_return(q, a, c)
                        next_j = (j - 1) % (s + 1)
                        self.assertEqual(result['endpoint'],
                                         boundary_state(q, branch + 5 * next_j,
                                                        7 - branch + 5 * (s - next_j)))
                        clock += result['elapsed']
                        visits += result['terminal_visits']
                    self.assertEqual((clock, visits), (claim['period'], claim['terminal_visits']))

    def test_binary_parameter_controls(self):
        q, s = 2**1000 + 5, 2**1000 + 3
        for branch in (2, 3):
            claim = boundary_cycle(q, s, branch)
            self.assertEqual(claim['period'], (s + 1) * (4 * q*q + 5 * q*s + 21*q + 5))
            self.assertEqual(claim['terminal_visits'], 5*q*(s + 1) + 1)
            jump = boundary_return(q, branch, 7 - branch + 5*s)
            self.assertEqual(jump['endpoint'], boundary_state(q, branch + 5*s, 7 - branch))
        a = 5 * (2**1000 + 7)
        claim = count_channel_cycle(q, a)
        self.assertEqual(claim['period'], (a // 5 + 1) * (q * (4*q + a + 21) + 5))
        self.assertEqual(claim['terminal_visits'], q*(a + 5) + 1)

    def test_guards(self):
        for args in ((4, 0, 3), (5, -1, 3), (5, 0, 4), (True, 0, 3)):
            with self.assertRaises(ValueError):
                boundary_cycle(*args)
        for a, c in ((2, 4), (4, 20), (5, 20), (6, 20)):
            with self.assertRaises(ValueError):
                boundary_return(5, a, c)
        for a in (0, 15, 19, 21, True):
            with self.assertRaises(ValueError):
                count_channel_cycle(5, a)
        for q, b, e in ((4, 20, 3), (5, 11, 3), (5, 20, 7)):
            with self.assertRaises(ValueError):
                follow_to_boundary(q, b, e)


if __name__ == '__main__':
    unittest.main()
