from collections import Counter
from itertools import permutations, product
from random import Random
import unittest

from arithmetic_return_family import inverse_sweep
from exploratory_leads import apply_word, inverse_gate, order_conjugator
from gate_history_retiming import (WorkLimit, optimal_inert_cut, order_heights,
    prefix_formula, prefix_reversal_order, retime, step, terminal_potential)
from scalar_counter import _advance
from snaperz import states, sweep


def literal_scheduled(state, order):
    state = list(state)
    for i in order:
        if state[i] == 1:
            state[i], state[i+1] = state[i+1]+1, 0
        elif state[i] >= 2:
            state[i] -= 1
            state[i+1] += 1
    return tuple(state)


class GateRetimingTests(unittest.TestCase):
    def test_every_small_state_order_and_prefix_formula(self):
        for width in range(2, 6):
            for order in permutations(range(width-1)):
                old_word = order_conjugator(order)
                heights = order_heights(order)
                self.assertEqual(tuple(old_word.count(i) for i in range(width-1)), heights)
                for initial in states(width):
                    expected = initial
                    for gate in reversed(old_word):
                        expected = inverse_gate(expected, gate)
                    encoded = retime(initial, order)
                    self.assertEqual(encoded, expected)
                    self.assertEqual(encoded, prefix_formula(initial, order))
                    self.assertEqual(retime(encoded, order, undo=True), initial)
                    self.assertEqual(apply_word(encoded, old_word), initial)
                    after = literal_scheduled(encoded, order)
                    self.assertEqual(after, retime(sweep(initial), order))

    def test_complete_gate_events_are_shifted_not_just_endpoints(self):
        rng = Random(1927)
        for width in range(2, 9):
            for _ in range(12):
                initial = tuple(rng.randrange(5) for _ in range(width))
                order = list(range(width-1))
                rng.shuffle(order)
                heights = order_heights(order)
                start = initial
                for _ in range(heights[-1]):
                    start = inverse_sweep(start)
                events = {}
                for time in range(1-heights[-1], 11):
                    start, events[time] = step(start)
                current = retime(initial, order)
                for time in range(1, 11):
                    current, observed = step(current, order)
                    for gate, delay in enumerate(heights):
                        self.assertEqual(observed[gate], events[time-delay][gate])

    def test_terminal_count_needs_endpoint_correction_on_open_blocks(self):
        corrected = 0
        for width in range(3, 7):
            order = tuple(reversed(range(width-1)))
            delay = order_heights(order)[-1]
            for initial in states(width):
                physical, scheduled = list(initial), retime(initial, order)
                original_visits = scheduled_visits = 0
                for _ in range(7):
                    original_visits += physical[-1]
                    scheduled_visits += scheduled[-1]
                    _advance(physical)
                    scheduled = literal_scheduled(scheduled, order)
                self.assertEqual(retime(scheduled, order, undo=True), tuple(physical))
                before = terminal_potential(initial, delay)
                after = terminal_potential(physical, delay)
                self.assertEqual(original_visits, scheduled_visits-before+after)
                corrected += before != after
        self.assertGreater(corrected, 0)

    def test_cut_optimizer_matches_all_orders_on_small_canonical_phases(self):
        for width in range(2, 6):
            root = (width,)+(0,)*(width-1)
            initial = root
            for _ in range(3):
                result = optimal_inert_cut(initial, range(1, width), 1000)
                maxima = [0]*(width-1)
                for order in permutations(range(width-1)):
                    current, pending = retime(initial, order), set(range(width-1))
                    for time in range(1, 1001):
                        current, events = step(current, order)
                        for gate in tuple(pending):
                            if events[gate][0] != events[gate][1]:
                                maxima[gate] = max(maxima[gate], time)
                                pending.remove(gate)
                        if not pending:
                            break
                    self.assertFalse(pending)
                self.assertEqual([r['best_first_contact'] for r in result['cut_records']], maxima)
                initial = sweep(initial)

    def test_canonical_full_cycle_keeps_terminal_visits(self):
        for width in range(2, 17):
            root = (width,)+(0,)*(width-1)
            original, period, visits = root, 0, 0
            while True:
                visits += original[-1]
                original = sweep(original)
                period += 1
                if original == root:
                    break
            for delay in {0, (width-2)//2, width-2}:
                order = prefix_reversal_order(width, delay)
                self.assertEqual(retime(root, order), root)
                current, shifted_visits = root, 0
                for time in range(1, period+1):
                    shifted_visits += current[-1]
                    current = literal_scheduled(current, order)
                    self.assertEqual(current == root, time == period)
                self.assertEqual(shifted_visits, visits)

    def test_caps_and_invalid_orders(self):
        with self.assertRaises(WorkLimit):
            optimal_inert_cut((4, 0, 0, 0), (3,), max_forward_sweeps=1)
        for order in ((), (1, 1), (1, 0, 3), (False,)):
            with self.assertRaises(ValueError):
                order_heights(order)
        with self.assertRaises(ValueError):
            retime((2, 0), (0, 1))
        with self.assertRaises(ValueError):
            optimal_inert_cut((2, 0), (0,))
        with self.assertRaises(ValueError):
            step((2, -1))
        work = Counter()
        retime((6, 0, 0, 0, 0, 0), tuple(reversed(range(5))), work)
        self.assertEqual(work['conjugation_gates'], 10)


if __name__ == '__main__':
    unittest.main()
