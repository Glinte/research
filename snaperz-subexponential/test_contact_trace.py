import gc
import random
import unittest

from contact_trace import TraceFactory, TraceLimit


class ContactTraceTests(unittest.TestCase):
    def check_word(self, factory, node, word):
        self.assertEqual(node.length, len(word))
        union = 0
        for row in word:
            union |= row
        self.assertEqual(node.mask, union)
        for start in range(len(word) + 1):
            for stop in range(start, len(word) + 1):
                expected = 0
                for row in word[start:stop]:
                    expected |= row
                self.assertEqual(factory.range_or(node, start, stop), expected)
                for cut in range(7):
                    hit = next((i for i in range(start, stop)
                                if cut == 0 or word[i] & (1 << (cut - 1))), None)
                    self.assertEqual(factory.first(node, cut, start, stop), hit)

    def test_composed_word_algebra(self):
        rng = random.Random(2718)
        factory = TraceFactory()
        pool = [(factory.constant(mask), [mask]) for mask in (0, 1, 2, 3, 5, 7)]
        pool.append((factory.empty, []))
        for _ in range(150):
            node, word = rng.choice(pool)
            other, other_word = rng.choice(pool)
            choice = rng.randrange(6)
            if choice == 0 and len(word) + len(other_word) <= 25:
                result, expected = factory.concat(node, other), word + other_word
            elif choice == 1:
                copies = rng.randrange(4) if len(word) < 9 else 1
                result, expected = factory.repeat(node, copies), word * copies
            elif choice == 2:
                start = rng.randrange(len(word) + 1)
                length = rng.randrange(len(word) - start + 1)
                result = factory.slice(node, start, length)
                expected = word[start:start + length]
            elif choice == 3:
                width = rng.randrange(4)
                result = factory.restrict(node, width)
                expected = [row & ((1 << width) - 1) for row in word]
            elif choice == 4:
                offset = rng.randrange(4)
                result = factory.shift(factory.restrict(node, 3), offset)
                expected = [(row & 7) << offset for row in word]
            else:
                right_word = list(reversed(word))
                right = factory.empty
                for row in right_word:
                    right = factory.concat(right, factory.constant(row & 7))
                result = factory.product(factory.restrict(node, 3), right, 3)
                expected = [(a & 7) | ((b & 7) << 3) for a, b in zip(word, right_word)]
            self.check_word(factory, result, expected)
            pool.append((result, expected))

    def test_huge_repeats_and_erasure_events(self):
        factory = TraceFactory()
        base = factory.concat(factory.constant(4), factory.constant(6))
        word = factory.repeat(base, 10**50)
        self.assertEqual(factory.first(word, 2, 10**40), 10**40 + 1)
        self.assertIsNone(factory.first(word, 1))
        self.assertEqual(factory.events(word, 3), (2,))
        self.assertEqual(factory.range_or(word, 10**40 + 1, 10**49), 6)
        ordinary = factory.empty
        rows = [4, 6, 7, 5, 6, 7]
        for row in rows:
            ordinary = factory.concat(ordinary, factory.constant(row))
        events = factory.events(ordinary, 3)
        self.assertEqual(events, (2, 3, 4))
        eroder = factory.eroding(ordinary, 3, events)
        expected = [row & ((1 << (3 - sum(e <= t for e in events))) - 1)
                    for t, row in enumerate(rows, 1)]
        self.check_word(factory, eroder, expected)
        self.assertEqual(factory.events(eroder, 3), events)

    def test_balanced_append_and_weak_interning(self):
        factory = TraceFactory()
        word = factory.empty
        for i in range(5000):
            word = factory.concat(word, factory.constant(i % 3))
        self.assertLess(word.height, 20)
        self.assertEqual(factory.first(word, 2, 4996), 4997)
        seen, pending = set(), [word]
        while pending:
            node = pending.pop()
            if node.identity in seen:
                continue
            seen.add(node.identity)
            if node.kind == 'concat':
                left, right = node.args
                self.assertLessEqual(abs(left.height - right.height), 1)
                self.assertEqual(node.height, 1 + max(left.height, right.height))
                pending.extend((left, right))
        gc.collect()
        self.assertEqual(len(factory.nodes), len(seen))
        other = factory.constant(127, 123)
        self.assertIs(other, factory.constant(127, 123))
        del other
        gc.collect()
        self.assertEqual(len(factory.nodes), len(seen))

    def test_caps_and_invalid_operations(self):
        with self.assertRaises(TraceLimit):
            TraceFactory(node_cap=0).constant(1)
        factory = TraceFactory()
        with self.assertRaises(ValueError):
            factory.product(factory.constant(2), factory.constant(1), 1)
        with self.assertRaises(ValueError):
            factory.slice(factory.constant(1), 1, 1)
        with self.assertRaises(ValueError):
            factory.first(factory.constant(1), 1, 2)


if __name__ == '__main__':
    unittest.main()
