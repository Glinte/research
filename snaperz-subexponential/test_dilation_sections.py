import unittest
from math import isqrt

from dilation_sections import (DilationSection, ReturnBudgetExceeded,
    balanced_section, balanced_cardinality_bound, balanced_cardinality,
    pack_balanced, unpack_balanced, binary_tail_encode, dilate_word,
    literal_return, canonical_count)
from scalar_counter import streaming_count
from snaperz import states, sweep


def compositions(total):
    if total == 0:
        yield ()
    for first in range(1, total+1):
        for rest in compositions(total-first):
            yield (first,)+rest


def ordinary_orbit(root):
    result, current = [], root
    while not result or current != root:
        result.append(current)
        current = sweep(current)
    return result


class DilationSectionTests(unittest.TestCase):
    def test_every_small_block_partition(self):
        for width in range(1, 8):
            domain = tuple(states(width))
            for weights in compositions(width):
                section = DilationSection(weights)
                image = {}
                for state in domain:
                    word = section.decode(state)
                    if word is not None:
                        self.assertEqual(section.encode(word), state)
                        self.assertNotIn(word, image)
                        image[word] = state
                self.assertEqual(section.cardinality(), len(image))

    def test_multiplicative_dilation_and_root_entrance(self):
        for width in range(1, 6):
            for r in range(1, 5):
                for s in range(1, 5):
                    small = DilationSection((s,)*width)
                    outer = DilationSection((r,)*(s*width))
                    combined = DilationSection((r*s,)*width)
                    for state in states(width):
                        self.assertEqual(outer.encode(small.encode(state)), combined.encode(state))
                    source = (r*width,)+(0,)*(r*width-1)
                    for _ in range(r-1):
                        source = sweep(source)
                    self.assertEqual(source, DilationSection((r,)*width).encode((width,)+(0,)*(width-1)))

    def test_balanced_bound_and_canonical_counts(self):
        for width in range(1, 21):
            reference = streaming_count(width)
            for grain in {1, isqrt(width), max(1, width-1)}:
                section = balanced_section(width, grain)
                self.assertEqual(section.cardinality(), balanced_cardinality(width, grain))
                self.assertLessEqual(section.cardinality(), balanced_cardinality_bound(width, grain))
                result = canonical_count(width, grain, reference['period'])
                for key in ('period', 'epsilon', 'pulses'):
                    self.assertEqual(result[key], reference[key])
                self.assertEqual(result['work']['source_sweeps'], reference['period'])
                self.assertEqual(result['work']['source_gates'], (width-1)*reference['period'])
                self.assertLessEqual(result['section_returns'], section.cardinality())

    def test_exact_small_catalan_coordinates(self):
        for width in range(1, 10):
            for grain in range(1, width+2):
                section = balanced_section(width, grain)
                found = set()
                for state in states(width):
                    result = unpack_balanced(width, grain, state)
                    if result is not None:
                        word, bit = result
                        self.assertEqual(pack_balanced(width, grain, word, bit), state)
                        self.assertNotIn(result, found)
                        found.add(result)
                self.assertEqual(len(found), balanced_cardinality(width, grain))
                self.assertEqual(len(found), section.cardinality())

    def test_binary_tail_composition(self):
        tails = ((), (0,), (1,), (0, 1), (1, 0), (0, 0, 1))
        for width in range(1, 5):
            for word in states(width):
                for r, s in ((2, 2), (2, 3), (3, 2)):
                    for outer_tail in tails:
                        for inner_tail in tails:
                            nested = binary_tail_encode(r, binary_tail_encode(s, word, inner_tail), outer_tail)
                            direct = binary_tail_encode(r*s, word, dilate_word(inner_tail, r)+outer_tail)
                            self.assertEqual(nested, direct)

    def test_nested_return_weights(self):
        for width in range(1, 4):
            for r, s in ((2, 2), (2, 3), (3, 2)):
                outer = DilationSection((r,)*(s*width))
                inner = DilationSection((s,)*width)
                combined = DilationSection((r*s,)*width)
                for word in states(width):
                    direct = literal_return(combined, word, 100000)
                    current = inner.encode(word)
                    elapsed = visits = 0
                    while True:
                        event = literal_return(outer, current, 100000)
                        current = event.endpoint
                        elapsed += event.elapsed
                        visits += event.terminal_visits
                        decoded = inner.decode(current)
                        if decoded is not None:
                            break
                    self.assertEqual((decoded, elapsed, visits),
                                     (direct.endpoint, direct.elapsed, direct.terminal_visits))

    def test_crosses_an_ordinary_orbit(self):
        section = DilationSection((2,)*4)
        root = (2, 0, 2, 0)
        event = literal_return(section, root, 100)
        self.assertEqual((event.endpoint, event.elapsed), ((1, 1, 2, 0), 10))
        self.assertNotIn(event.endpoint, ordinary_orbit(root))

    def test_two_point_section_and_budget(self):
        width = 10
        section = DilationSection((1, width-1))
        self.assertEqual(section.cardinality(), 2)
        expansion = literal_return(section, (width, 0), 100)
        self.assertEqual((expansion.endpoint, expansion.elapsed), ((1, 1), width-1))
        period = streaming_count(width)['period']
        back = literal_return(section, (1, 1), 100)
        self.assertEqual((back.endpoint, back.elapsed), ((width, 0), period-width+1))
        work = {}
        with self.assertRaises(ReturnBudgetExceeded):
            literal_return(section, (1, 1), back.elapsed-1, work)
        self.assertEqual(work['source_sweeps'], back.elapsed-1)

    def test_invalid_input(self):
        for weights in ((), (0,), (True,), (1.5,)):
            with self.assertRaises(ValueError):
                DilationSection(weights)
        section = DilationSection((2, 2))
        for word in ((0, 2), (1,), (True, 1), (3, 0)):
            with self.assertRaises(ValueError):
                section.encode(word)
        for state in ((1, 1), (True, 1, 1, 1), (1, 2, 1, 0)):
            self.assertIsNone(section.decode(state))
        for cap in (0, -1, True, 1.5):
            with self.assertRaises(ValueError):
                canonical_count(4, 2, cap)


if __name__ == '__main__':
    unittest.main()
