from collections import Counter
import unittest

from five_cell_audit import reference_sweep
from seven_cell_channel import channel_round, enter_channel, first_return_channel, in_target_section
from seven_channel_certificate import verify_certificate


def replay(q, a, c):
    state, elapsed, visits, returns = (1, 1, 2, 3, 4 * q, a, c), 0, 0, 0
    work = Counter()
    while not in_target_section(state):
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        if elapsed > 100000:
            raise AssertionError('independent replay cap exceeded')
    return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits,
                head_one_returns=returns), work


class SevenCellChannelTests(unittest.TestCase):
    def test_unbounded_symbolic_certificate(self):
        certificate = verify_certificate()
        self.assertEqual([x['final_boxes'] for x in certificate], [3, 1, 1, 1])

    def test_literal_first_entrances(self):
        for q in range(5, 10):
            for a in range(14, 49):
                for c in (7, 8, 11):
                    expected, _ = replay(q, a, c)
                    actual = enter_channel(q, a, c)
                    self.assertEqual({key: actual[key] for key in expected}, expected)

    def test_complete_controller_rounds(self):
        from four_cell_dynamics import section_prefix, section_return
        work = Counter()
        for q in range(5, 16):
            for a, c in ((19, 7), (23, 8), (40, 50)):
                z, elapsed, visits = (1, 2, 3, 4 * q, a, c), 0, 0
                for _ in range(8 * q + 2):
                    self.assertFalse(in_target_section((1,) + z))
                    visits += section_prefix(z, z[0] + 1, work)
                    z, duration = section_return(z, work)
                    elapsed += duration
                actual = channel_round(q, a, c)
                self.assertEqual((actual['endpoint'], actual['elapsed'], actual['terminal_visits']),
                                 ((1,) + z, elapsed, visits))

    def test_binary_cubic_family_and_mass(self):
        r = 2**5000 + 7
        result = enter_channel(r, 5 * r + 14, 7)
        self.assertEqual(result['endpoint'], (1, 1, 5 * r + 17, 4 * r, 3, 4, 2))
        self.assertEqual(result['elapsed'], 9 * r**3 + 40 * r**2 + 9 * r + 25)
        self.assertEqual(result['terminal_visits'], 5 * r**2 + 4)
        self.assertEqual(result['head_one_returns'], 8 * r**2 + 2 * r + 8)
        self.assertEqual(sum(result['endpoint']), 9 * r + 28)
        self.assertTrue(in_target_section(result['endpoint']))

    def test_guards(self):
        for values in ((4, 20, 10), (5, 13, 10), (5, 20, 6), (True, 20, 10), (5, 20.0, 10)):
            with self.assertRaises(ValueError):
                enter_channel(*values)
        with self.assertRaises(ValueError):
            channel_round(5, 18, 7)
        with self.assertRaises(ValueError):
            first_return_channel(5, 18)

    def test_literal_positive_section_returns(self):
        work = Counter()
        for q in range(5, 15):
            for a in range(19, 55):
                source = (1, 2, 0, 2, 4 * q, a, 4)
                self.assertTrue(in_target_section(source))
                state, elapsed, visits, returns = source, 0, 0, 0
                while elapsed == 0 or not in_target_section(state):
                    visits += state[-1] == 1
                    state = reference_sweep(state, work)
                    elapsed += 1
                    returns += state[0] == 1
                    self.assertLess(elapsed, 100000)
                actual = first_return_channel(q, a)
                self.assertEqual((actual['endpoint'], actual['elapsed'],
                                  actual['terminal_visits'], actual['head_one_returns']),
                                 (state, elapsed, visits, returns))

    def test_fixed_mass_quadratic_clock(self):
        mass = 10**80 + 19
        q = 10**40 + 5
        outputs = [first_return_channel(q + 5 * t, mass - 4 * (q + 5 * t) - 9)
                   for t in range(3)]
        self.assertEqual(outputs[2]['elapsed'] - 2 * outputs[1]['elapsed'] + outputs[0]['elapsed'],
                         -40 * (mass + 12))
        self.assertEqual(outputs[2]['terminal_visits'] - 2 * outputs[1]['terminal_visits']
                         + outputs[0]['terminal_visits'], -200)
        for i in range(7):
            self.assertEqual(outputs[2]['endpoint'][i] - 2 * outputs[1]['endpoint'][i]
                             + outputs[0]['endpoint'][i], 0)


if __name__ == '__main__':
    unittest.main()
