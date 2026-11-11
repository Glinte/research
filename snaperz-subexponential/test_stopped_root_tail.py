import unittest

from mass_prefix import partial_sweep
from queue_arrival_obstruction import queue_run
from snaperz import states, sweep
from stopped_embedding import BUFFERS, embed
from stopped_root_tail import (
    erase_step, first_event_from_terminal_oracle, longest_terminal_run,
    pack, replay_stopped_to_root, unpack,
)


class StoppedRootTailTests(unittest.TestCase):
    def test_whole_domain_identity_and_round_trip(self):
        for m in range(8):
            for prefix in states(m):
                for extra in (1, 2, 5):
                    start = pack(prefix, m + extra)
                    self.assertEqual(unpack(start), prefix)
                    self.assertEqual(partial_sweep(start),
                                     pack(erase_step(prefix), len(start)))

    def test_complete_trajectory_and_exact_gate_ledger(self):
        for m in range(1, 8):
            for prefix in states(m):
                independent = queue_run(prefix, detect_cycle=True)
                if independent['status'] != 'complete':
                    continue
                expected_events = independent['departures']
                for extra in (1, 3):
                    result = replay_stopped_to_root(pack(prefix, m + extra))
                    self.assertEqual(result['status'], 'root')
                    self.assertEqual(result['events'], expected_events)
                    self.assertEqual(result['absorption_time'], independent['elapsed_ticks'])
                    self.assertEqual(result['gates'], independent['work']['local_gates'] + result['sweeps'])

    def test_root_basin_oracle_recovers_first_events(self):
        for m in range(1, 7):
            for prefix in states(m):
                independent = queue_run(prefix, detect_cycle=True)
                if independent['status'] != 'complete':
                    continue

                def literal_oracle(start, horizon):
                    current = start
                    for _ in range(horizon):
                        if current[0] == len(current):
                            break
                        current = partial_sweep(current)
                    return current[-1]

                result = first_event_from_terminal_oracle(prefix, literal_oracle)
                self.assertEqual(result['first_event'], independent['departures'][0])
                self.assertLessEqual(result['oracle_calls'], 2 * m + 1)
                self.assertLessEqual(result['maximum_horizon_bits'], 2 * m + 1)

    def test_non_erodible_prefix_never_reaches_the_root(self):
        prefix = (1, 2, 1, 0)
        start = pack(prefix, 7)
        current = start
        for t in range(1, 31):
            current = partial_sweep(current)
            self.assertEqual(current[-3:], (3, 0, 0))
            if t % 3 == 0:
                self.assertEqual(current, start)
        self.assertEqual(replay_stopped_to_root(start, step_cap=20)['status'], 'step_cap')

    def test_root_basin_promise_excludes_the_old_permanent_buffer_padding(self):
        for h in BUFFERS:
            # A root pile of size one formally fits, but its prefix is nonerodible.
            start = embed((2, 0), h)
            prefix = unpack(start)
            result = queue_run(prefix, detect_cycle=True)
            self.assertEqual(result['status'], 'silent_cycle')

    def test_actual_canonical_run_and_ones_entrance(self):
        witness = longest_terminal_run(17)
        self.assertEqual((witness['period'], witness['longest_run'], witness['phase']),
                         (467, 436, 16))
        self.assertEqual(witness['source'], (1,) * 17)
        result = replay_stopped_to_root(witness['source'])
        self.assertEqual((result['first_event'], result['absorption_time']), (436, 451))
        current = witness['source']
        for t in range(witness['longest_run']):
            self.assertEqual(current[-1], 1)
            self.assertEqual(partial_sweep(current), sweep(current))
            current = partial_sweep(current)
        self.assertEqual(current[-1], 0)

    def test_no_unsupported_canonical_or_general_basin_claim(self):
        # A canonical state can lie outside this root-tail domain.
        root = (4, 0, 0, 0)
        canonical = sweep(root)
        with self.assertRaises(ValueError):
            unpack(canonical)
        with self.assertRaises(ValueError):
            pack((1,), 1)
        with self.assertRaises(ValueError):
            first_event_from_terminal_oracle((1,), lambda start, t: 1)
        self.assertEqual(replay_stopped_to_root((3, 0, 0))['absorption_time'], 0)
        self.assertEqual(longest_terminal_run(17, sweep_cap=2)['status'], 'step_cap')


if __name__ == '__main__':
    unittest.main()
