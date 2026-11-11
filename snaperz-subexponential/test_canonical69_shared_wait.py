import unittest

from canonical69_shared_wait import (
    WorkLimit, literal_cycle, shared_wait_block,
)
from canonical69_shared_wait_audit import independent_advance
from snaperz import states, sweep


class SharedWaitTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.block = shared_wait_block()

    def test_ordinary_suffix_cycle_explains_both_corrections(self):
        source = self.block['right_source']
        self.assertEqual(source['period'], 3430)
        self.assertEqual(source['terminal_visits'], 3202)
        self.assertEqual([(x['start'], x['duration'], x['phase_correction'])
                          for x in source['excursions']], [(0, 2567, 14), (2822, 353, 39)])
        self.assertEqual(literal_cycle([1], 1), ((1,),))

    def test_full_canonical_entrance_endpoint_and_parity(self):
        block = self.block
        entrance, _ = independent_advance((1,)*69, 366775)
        self.assertEqual(entrance, block['start'])
        endpoint, visits = independent_advance(entrance, block['elapsed'])
        self.assertEqual(endpoint, block['endpoint'])
        self.assertEqual(visits, 64040)
        self.assertEqual(block['terminal_parity'], 0)
        self.assertEqual(block['source_first_event']-102, block['prefix_first_event'])
        self.assertEqual((block['prefix_first_event']-1)//3430, 20)
        self.assertEqual(block['work']['prefix_gates']+block['work']['suffix_and_phase_gates'], 3010297)

    def test_guard_stops_before_interaction_and_next_normal_exit_fails(self):
        block = self.block
        before = block['first_contact_input']
        contact, _ = independent_advance(before, 1)
        self.assertEqual(sum(before[:42]), 42)
        self.assertGreater(sum(contact[:42]), 42)
        after, _ = independent_advance(before, 61)
        self.assertNotIn(after[-13:], block['right_source']['tail_phases'])

    def test_independence_with_arbitrary_nonquiet_final_suffix(self):
        suffixes = [v for n in range(1, 5) for v in states(n)]
        for n in range(1, 6):
            for u in states(n):
                for v in suffixes:
                    left, right, whole = u, v, u+v
                    for _ in range(8):
                        next_left = sweep(left)
                        if next_left[-1]:
                            # The boundary sees the updated left state;
                            # its positive right head destroys this cut.
                            actual, _ = independent_advance(whole, 1)
                            self.assertGreater(sum(actual[:n]), n)
                            break
                        left, right = next_left, sweep(right)
                        whole, _ = independent_advance(whole, 1)
                        self.assertEqual(whole, left+right)

    def test_budget_expiry_does_not_return_a_partial_block(self):
        with self.assertRaises(WorkLimit):
            shared_wait_block(1000)
        with self.assertRaises(WorkLimit):
            shared_wait_block(10_000)
        with self.assertRaises(ValueError):
            literal_cycle((1,), 0)


if __name__ == '__main__':
    unittest.main()
