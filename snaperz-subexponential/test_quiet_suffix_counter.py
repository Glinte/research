import unittest

from quiet_suffix_counter import QuietSuffixCounter
from snaperz import reference_count, states, sweep


QUIET_SIX = (3, 1, 0, 2, 0, 0)


class QuietSuffixTests(unittest.TestCase):
    def test_atlas_certificates(self):
        counter = QuietSuffixCounter(quiet_width=8)
        self.assertEqual(counter.work['atlas_states'], sum(1 for n in range(1, 9) for _ in states(n)))
        for cycle in counter.cycles:
            self.assertEqual(len(set(cycle)), len(cycle))
            for a, b in zip(cycle, cycle[1:] + cycle[:1]):
                self.assertEqual(a[-1], 0)
                self.assertEqual(sweep(a), b)

    def test_all_small_prefixes_and_quiet_suffixes(self):
        counter = QuietSuffixCounter(quiet_width=6, prefix_budget=10000, query_budget=32)
        quiet_four = (1, 2, 1, 0)
        for n in range(1, 7):
            for prefix in states(n):
                source = prefix + quiet_four + QUIET_SIX
                jump = counter.macro(source)
                if jump is None:
                    continue
                endpoint, steps, _ = jump
                current = source
                for _ in range(steps):
                    self.assertEqual(current[-1], 0)
                    self.assertNotEqual(current, (len(source),) + (0,) * (len(source) - 1))
                    current = sweep(current)
                self.assertEqual(current, endpoint)

    def test_reuse_under_quiet_block_exchange(self):
        counter = QuietSuffixCounter(quiet_width=6)
        a = QUIET_SIX
        b = (1, 3, 0, 2, 0, 0)
        prefix = (12,) + (0,) * 11
        first = counter.macro(prefix + a + b)
        work = counter.work['prefix_sweeps']
        second = counter.macro(prefix + b + a)
        self.assertEqual(first[1], 10)
        self.assertEqual(second[1], 10)
        self.assertFalse(first[2])
        self.assertTrue(second[2])
        self.assertEqual(counter.work['prefix_sweeps'], work)
        self.assertEqual(first[0][:12], second[0][:12])
        self.assertEqual(first[0][12:18], second[0][18:])
        self.assertEqual(first[0][18:], second[0][12:18])

    def test_constructor_cap_returns_only_a_proved_partial_block(self):
        counter = QuietSuffixCounter(quiet_width=6, prefix_budget=3, query_budget=3)
        source = (12,) + (0,) * 11 + QUIET_SIX
        endpoint, steps, _ = counter.macro(source)
        self.assertEqual(steps, 3)
        current = source
        for _ in range(steps):
            current = sweep(current)
        self.assertEqual(endpoint, current)
        self.assertEqual(counter.work['prefix_sweeps'], 3)

    def test_complete_counts_and_parity(self):
        counter = QuietSuffixCounter(quiet_width=6)
        for n in (*range(1, 19), 21, 24, 30):
            got, expected = counter.count(n), reference_count(n)
            self.assertEqual(got['status'], 'exact')
            for key in ('period', 'epsilon', 'pulses'):
                self.assertEqual(got[key], expected[key])
            self.assertEqual(got['literal_sweeps'] + got['skipped_sweeps'], got['period'])

    def test_no_guessed_result_at_iteration_cap(self):
        result = QuietSuffixCounter(quiet_width=4, prefix_budget=0).count(30, iteration_budget=2)
        self.assertEqual(result['status'], 'iteration_budget')
        self.assertEqual(result['elapsed'], 2)
        for key in ('period', 'epsilon', 'pulses'):
            self.assertNotIn(key, result)

    def test_zero_prefix_budget_falls_back_exactly(self):
        result = QuietSuffixCounter(quiet_width=6, prefix_budget=0).count(16)
        self.assertEqual(result['period'], 466)
        self.assertEqual(result['skipped_sweeps'], 0)
        self.assertEqual(result['work']['prefix_sweeps'], 0)

    def test_macro_span_is_bounded_by_literal_prefix_construction(self):
        counter = QuietSuffixCounter(quiet_width=8)
        result = counter.count(30)
        construction = counter.work['prefix_sweeps']
        self.assertTrue(all(block.steps <= construction for block in counter.cache.values()))
        self.assertLessEqual(result['period'], (construction + 1) * result['iterations'])
        self.assertGreater(result['largest_jump'], 100)


if __name__ == '__main__':
    unittest.main()
