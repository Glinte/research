"""Literal trajectory and information-witness checks for deleted ECO fibres."""

from itertools import product
import unittest

from fibre_readout import PackedFibre, composition, hidden_bits, profile_bound, separators
from mass_prefix import partial_sweep, project
from snaperz import sweep


def is_catalan(state):
    running = 0
    for i, value in enumerate(state, 1):
        running += value
        if value < 0 or running < i:
            return False
    return running == len(state)


class FibreReadoutTests(unittest.TestCase):
    def test_separator_encoding(self):
        for length in range(10):
            for bits in product((0, 1), repeat=length):
                parts = composition(bits)
                self.assertEqual(sum(parts), length + 1)
                self.assertEqual(separators(parts), bits)

    def test_complete_small_physical_readouts(self):
        for retained in range(3, 12):
            for removed in range(1, 10):
                length = hidden_bits(retained, removed)
                for bits in product((0, 1), repeat=length):
                    packed = PackedFibre.from_bits(retained, removed, bits)
                    physical = packed.physical_at(0)
                    self.assertTrue(is_catalan(physical))
                    self.assertEqual(project(physical, retained),
                                     (retained - 1, 1) + (0,) * (retained - 2))
                    for time in range(length + 1):
                        self.assertEqual(physical, packed.physical_at(time))
                        projected = project(physical, retained)
                        self.assertEqual(projected, packed.projected_at(time))
                        if time < length:
                            ordinary, held = sweep(projected), partial_sweep(projected)
                            self.assertNotEqual(ordinary, held)
                            physical = sweep(physical)
                            self.assertEqual(project(physical, retained),
                                             ordinary if bits[time] else held)

    def test_full_observed_history_leaves_unread_bits_independent(self):
        for length in range(1, 9):
            retained, removed = length + 2, length
            histories = {}
            for bits in product((0, 1), repeat=length):
                packed = PackedFibre.from_bits(retained, removed, bits)
                physical = packed.physical_at(0)
                history = []
                for time in range(length + 1):
                    history.append((physical[0], project(physical, retained)))
                    histories.setdefault((time, tuple(history)), []).append(bits)
                    if time < length:
                        physical = sweep(physical)
            for time in range(length + 1):
                groups = [words for (t, _), words in histories.items() if t == time]
                self.assertEqual(len(groups), 1 << time)
                self.assertTrue(all(len(words) == 1 << (length - time) for words in groups))
                if time < length:
                    self.assertTrue(all({word[time] for word in words} == {0, 1} for words in groups))

    def test_final_projected_endpoints_are_pairwise_distinct(self):
        for length in range(1, 11):
            endpoints = set()
            for bits in product((0, 1), repeat=length):
                packed = PackedFibre.from_bits(length + 2, length, bits)
                endpoint = packed.projected_at(length)
                parts = []
                for value in endpoint[1:]:
                    if value == 0:
                        break
                    parts.append(value)
                self.assertEqual(separators(parts), bits)
                endpoints.add(endpoint)
            self.assertEqual(len(endpoints), 1 << length)

    def test_all_one_word_is_the_actual_canonical_checkpoint(self):
        for retained in range(3, 15):
            for removed in range(1, 15):
                length = hidden_bits(retained, removed)
                packed = PackedFibre.from_bits(retained, removed, (1,) * length)
                physical = (packed.width,) + (0,) * (packed.width - 1)
                for _ in range(removed + 1):
                    physical = sweep(physical)
                self.assertEqual(physical, packed.physical_at(0))
                for time in range(length + 1):
                    self.assertEqual(physical, packed.physical_at(time))
                    if time < length:
                        physical = sweep(physical)

    def test_information_bounds_and_exact_entropy_certificate(self):
        self.assertLess(3**39, 2**62)
        for length in range(1, 1001):
            result = profile_bound(length + 2, length)
            self.assertEqual(result["distinct_exact_profiles"], 1 << length)
            self.assertEqual(result["exact_profile_bits_at_least"], length)
            self.assertGreater(13 * result["one_third_error_fixed_length_bits_at_least"], length)

    def test_large_word_uses_packed_storage_without_a_profile_catalogue(self):
        bits = tuple(i % 3 == 0 for i in range(1022))
        packed = PackedFibre.from_bits(1024, 1022, map(int, bits))
        self.assertLessEqual(packed.code.bit_length(), 1022)
        self.assertTrue(is_catalan(packed.physical_at(1022)))
        self.assertEqual(project(packed.physical_at(1022), 1024), packed.projected_at(1022))

    def test_validation(self):
        for args in ((2, 1), (3, 0), (3.0, 1)):
            with self.assertRaises(ValueError):
                hidden_bits(*args)
        for bits in ((2,), (True,), (0.0,)):
            with self.assertRaises(ValueError):
                composition(bits)
        with self.assertRaises(ValueError):
            PackedFibre(4, 2, 4)
        with self.assertRaises(ValueError):
            PackedFibre.from_bits(4, 2, (1,))
        packed = PackedFibre(4, 2, 0)
        for method, time in ((packed.control, 2), (packed.physical_at, 3),
                             (packed.projected_at, -1)):
            with self.assertRaises(ValueError):
                method(time)


if __name__ == "__main__":
    unittest.main()
