import unittest

from completion_from_code import deletion_code
from eroding_prefix import ErasureClassifier
from prefix_completion_jumps import PrefixJumps, SweepLimit, count_prefix_jumps, run_from_prime
from prime_completion_counter import balanced_prefixes
from scalar_counter import _advance, streaming_count
from snaperz import states, sweep


def scalar_interval(state, duration):
    state = list(state)
    visits = 0
    for _ in range(duration):
        _advance(state)
        visits += state[-1]
    return tuple(state), visits


class PrefixCompletionTests(unittest.TestCase):
    def test_all_small_prefix_jump_endpoints_and_no_prime_inside(self):
        classifier = ErasureClassifier()
        for width in range(2, 8):
            for state in states(width):
                for cut in balanced_prefixes(state)[:-1]:
                    if classifier.classify(state[:cut])[0]:
                        continue
                    engine = PrefixJumps(10000)
                    code = engine.code(state[:cut])
                    after, clock, visits = engine.assemble(code, state[cut:])
                    expected, observed = scalar_interval(state, clock)
                    self.assertEqual((after, visits), (expected, observed))
                    current = state
                    for _ in range(clock):
                        self.assertGreater(len(balanced_prefixes(current)), 1)
                        current = sweep(current)

    def test_first_prime_returns_including_silent_orbits(self):
        for width in range(1, 9):
            for state in states(width):
                if len(balanced_prefixes(state)) != 1:
                    continue
                current, clock, visits = state, 0, 0
                while True:
                    current = sweep(current)
                    clock += 1
                    visits += current[-1]
                    if len(balanced_prefixes(current)) == 1:
                        break
                result = run_from_prime(state, 2 * clock, first_prime=True)
                self.assertEqual(result['status'], 'complete')
                self.assertEqual((result['state'], result['clock'], result['terminal_visits']),
                                 (current, clock, visits))
                self.assertNotIn('period', result)

    def test_canonical_counts_and_accounting(self):
        for width in range(1, 25):
            reference = streaming_count(width)
            for mode in ('none', 'queries', 'checkpoints'):
                result = count_prefix_jumps(width, cache_mode=mode)
                for key in ('period', 'epsilon', 'pulses'):
                    self.assertEqual(result[key], reference[key])
                work = result['work']
                self.assertEqual(work['scalar_sweeps'] + work['code_sweeps']
                                 + work['code_reused_clock'], result['period'])
                self.assertEqual(work['power_sweeps'] + work['arrival_sweeps']
                                 + work['cycle_skipped_sweeps'],
                                 result['period'] - work['scalar_sweeps'])
                if mode == 'none':
                    self.assertEqual(work['code_reused_clock'], 0)
                    self.assertEqual(work['stored_code_records'], 0)
        # The direct prime-source lap also handles a silent full orbit:
        # only its proper prefixes need to be erodible.
        silent = run_from_prime((2, 2, 0, 0), 100)
        self.assertEqual((silent['period'], silent['terminal_visits']), (3, 0))
        self.assertEqual(run_from_prime((4, 0, 0, 1, 0), 100)['period'], 11)

    def test_checkpoint_views_have_constructed_exact_codes(self):
        engine = PrefixJumps(10000)
        engine.code((1,) * 20)
        used = engine.work['code_sweeps']
        for state in list(engine.codes):
            expected = deletion_code(state, 10000)
            self.assertEqual(engine.code(state), expected['events'])
        self.assertEqual(engine.work['code_sweeps'], used)
        self.assertGreater(engine.work['stored_code_records'], engine.work['stored_code_arrays'])

    def test_prime_encoding_and_exit_branch(self):
        def prime(state):
            return (state[0] + 1,) + state[1:] + (0,)
        for width in range(1, 8):
            for state in states(width):
                following = sweep(prime(state))
                if state[0] >= 2:
                    self.assertEqual(following, prime(sweep(state)))
                else:
                    self.assertEqual(following[0], 1)
                    self.assertGreater(len(balanced_prefixes(following)), 1)

    def test_caps_and_validation(self):
        for cap in (0, 1, 2):
            result = count_prefix_jumps(2, sweep_cap=cap)
            self.assertEqual(result['status'], 'sweep_cap')
            self.assertNotIn('period', result)
        self.assertEqual(count_prefix_jumps(2, sweep_cap=3)['period'], 2)
        with self.assertRaises(SweepLimit):
            PrefixJumps(0).assemble((10,), (1,))
        with self.assertRaises(ValueError):
            PrefixJumps(100, cache_mode='unknown')
        with self.assertRaises(ValueError):
            run_from_prime((1, 1))
        with self.assertRaises(ValueError):
            count_prefix_jumps(4, first_prime=True)
        with self.assertRaises(ValueError):
            PrefixJumps(100).assemble((2, 2), (1,))


if __name__ == '__main__':
    unittest.main()
