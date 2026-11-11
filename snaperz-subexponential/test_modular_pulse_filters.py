import random
import unittest

from modular_pulse_filters import (Pulse, PulsePartition, check_predicate, intersect,
                                    partition_pulses, progression_count)


class ModularPulseTests(unittest.TestCase):
    def test_noncoprime_crt_and_interval_endpoints(self):
        self.assertEqual(intersect(Pulse(4, 1), Pulse(6, 3)), Pulse(12, 9))
        self.assertIsNone(intersect(Pulse(4, 1), Pulse(6, 2)))
        self.assertEqual(intersect(Pulse(4, 1), Pulse(2, 1)), Pulse(4, 1))
        self.assertEqual(intersect(Pulse(1, 0), Pulse(1, 5)), Pulse(1, 0))
        for start in range(-7, 7):
            for stop in range(start, 10):
                self.assertEqual(progression_count(Pulse(4, -1), start, stop),
                                 sum(t % 4 == 3 for t in range(start, stop)))

    def test_truth_counts_and_first_witness_against_literal_intervals(self):
        rng = random.Random(123)
        for _ in range(80):
            pulses = tuple(Pulse(rng.randrange(1, 10), rng.randrange(-10, 10))
                           for _ in range(rng.randrange(6)))
            start, stop = -11, 47
            result = partition_pulses(pulses, start, stop)
            self.assertIsInstance(result, PulsePartition)
            positions = [[] for _ in result.counts]
            for t in range(start, stop):
                positions[sum(p.at(t) << i for i, p in enumerate(pulses))].append(t)
            self.assertEqual(result.counts, tuple(map(len, positions)))
            for mask, times in enumerate(positions):
                self.assertEqual(result.first_time(mask), times[0] if times else None)
                self.assertEqual(result.count_pattern(mask, -5, 13), sum(-5 <= t < 13 for t in times))

    def test_huge_pulse_overlay_is_exact_without_word_construction(self):
        a = 1 << 128
        partition = partition_pulses((Pulse(a, a-1), Pulse(a+1, a)), 0, a*(a+1))
        self.assertEqual(partition.counts, (a*(a-1), a, a-1, 1))
        self.assertEqual(partition.first_time(3), a*(a+1)-1)
        accepted = check_predicate(partition, lambda mask: -1 <= (1 if mask & 1 else -1 if mask & 2 else 0) <= 1)
        self.assertEqual(accepted["status"], "accepted_exactly")
        rejected = check_predicate(partition, lambda mask: mask != 3)
        self.assertEqual((rejected["status"], rejected["failed_times"], rejected["witness_time"]),
                         ("rejected", 1, a*(a+1)-1))
        self.assertEqual(partition.work["time_positions_enumerated"], 0)

    def test_empty_duplicate_and_budgeted_partitions(self):
        empty = partition_pulses((), 4, 4)
        self.assertEqual(empty.counts, (0,))
        self.assertIsNone(empty.first_time(0))
        duplicate = partition_pulses((Pulse(3, 1), Pulse(3, 4)), 0, 12)
        self.assertEqual(duplicate.counts, (8, 0, 0, 4))
        capped = partition_pulses((Pulse(3, 1), Pulse(4, 1)), 0, 12, max_patterns=3)
        self.assertEqual(capped["status"], "inconclusive")
        self.assertNotIn("truth_pattern_counts", capped)
        self.assertEqual(check_predicate(capped, lambda mask: True), capped)


if __name__ == "__main__":
    unittest.main()
