import unittest
from collections import Counter

from snaperz import states, sweep
from spatial_inventory import (inventory, packed_inventory, realize,
                               inventory_counts, canonical_census)


def independent_inventory(state):
    positions = [i for i, value in enumerate(state) if value]
    counts = Counter((state[i], j-i)
                     for i, j in zip(positions, positions[1:]+[len(state)]))
    return tuple((a, length, count)
                 for (a, length), count in sorted(counts.items()))


class InventoryTests(unittest.TestCase):
    def test_exact_counts_and_realizations(self):
        counts = inventory_counts(9)
        for n in range(10):
            catalog = set(states(n))
            keys = set()
            for x in catalog:
                key = inventory(x)
                self.assertEqual(key, independent_inventory(x))
                keys.add(key)
            self.assertEqual(len(keys), counts['counts'][n])
            self.assertEqual(len(keys), len({packed_inventory(k) for k in keys}))
            for key in keys:
                x = realize(key)
                self.assertIn(x, catalog)
                self.assertEqual(inventory(x), key)

    def test_large_integer_encoding_and_rotation(self):
        self.assertNotEqual(packed_inventory(((1, 128, 1),)),
                            packed_inventory(((128, 1, 1),)))
        key = ((1, 129, 1), (129, 1, 1))
        x = realize(key)
        self.assertEqual(x, (129, 1)+(0,)*128)
        self.assertEqual(inventory(x), key)

    def test_complete_census(self):
        for n in range(1, 14):
            x = root = (n,)+(0,)*(n-1)
            counts = Counter()
            visits = 0
            while True:
                counts[independent_inventory(x)] += 1
                visits += x[-1]
                x = sweep(x)
                if x == root:
                    break
            result = canonical_census(n, sum(counts.values()))
            self.assertTrue(result['complete'])
            self.assertEqual(result['period'], sum(counts.values()))
            self.assertEqual(result['terminal_visits'], visits)
            self.assertEqual(result['max_observed_multiplicity'], max(counts.values()))
            self.assertEqual(result['distinct_observed_inventories'], len(counts))
            self.assertEqual(result['work']['retained_keys'], len(counts))

    def test_budget_does_not_certify_maximum(self):
        result = canonical_census(35, 100)
        self.assertFalse(result['complete'])
        self.assertFalse(result['maximum_is_certified'])
        self.assertIsNone(result['period'])
        self.assertIsNone(result['epsilon'])
        self.assertEqual(result['work']['sweeps'], 100)

    def test_inventory_does_not_determine_cyclic_order(self):
        # Both belong to the canonical width-five cycle.
        x = root = (5, 0, 0, 0, 0)
        trace = []
        while not trace or x != root:
            trace.append(x)
            x = sweep(x)
        self.assertEqual(inventory(trace[3]), inventory(trace[9]))
        # Their block orders are not dihedrally equivalent.
        first = ((2, 1), (1, 1), (1, 1), (1, 2))
        second = ((2, 1), (1, 1), (1, 2), (1, 1))
        orbit = {word[i:]+word[:i] for word in (first, first[::-1])
                 for i in range(len(word))}
        self.assertNotIn(second, orbit)

    def test_invalid_inputs(self):
        for x in [(0, 1), (-1, 2), (True,)]:
            with self.assertRaises(ValueError):
                inventory(x)
        with self.assertRaises(ValueError):
            realize(((2, 1, 1),))
        for n, budget in [(0, 1), (1, 0), (True, 1)]:
            with self.assertRaises(ValueError):
                canonical_census(n, budget)


if __name__ == '__main__':
    unittest.main()
