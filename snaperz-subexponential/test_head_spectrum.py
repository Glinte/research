import unittest
from itertools import combinations, combinations_with_replacement, product
from math import gcd, prod

from head_spectrum import digit_bound, pair_degree, triple_degree, witness
from linear_orbit_obstruction import cyclic_rank_over_rationals, factor_integer
from snaperz import sweep


def heads(width):
    root = (width,) + (0,) * (width - 1)
    x = root
    result = []
    while True:
        result.append(x[0])
        x = sweep(x)
        if x == root:
            return tuple(result)


def cover_cost(p, size=2):
    """Independent set-cover DP over all divisors, including partial powers."""
    components = [q ** k for q, k in factor_integer(p).items()]
    if not components:
        return 0
    order = min(size, len(components))
    demands = [prod(group) for group in combinations(components, order)]
    best = {0: 0}
    for d in range(2, p + 1):
        if p % d:
            continue
        cover = sum(1 << i for i, a in enumerate(demands) if d % a == 0)
        cost = sum(gcd(i, d) == 1 for i in range(d))
        for before, value in list(best.items()):
            after = before | cover
            best[after] = min(best.get(after, p + 1), value + cost)
    return best[(1 << len(demands)) - 1]


class HeadSpectrumTests(unittest.TestCase):
    def test_four_translates(self):
        for width in range(1, 10):
            h = heads(width)
            p = len(h)
            # Base > 4*width prevents carries in every four-term sum.
            b = (4 * width).bit_length()
            words = [sum(x << (b * j) for j, x in enumerate(h[i:] + h[:i]))
                     for i in range(p)]
            sums = set()
            for shifts in combinations_with_replacement(words, 4):
                value = sum(shifts)
                self.assertNotIn(value, sums, width)
                sums.add(value)

    def test_reset_ages(self):
        for width in range(5, 31):
            h = heads(width)
            p = len(h)
            start = [t for t in range(p) if h[t - 1] == 1]
            self.assertEqual(len(start) % 4, 0)
            for j, (t, end) in enumerate(zip(start, start[1:] + [p])):
                gap = end - t
                self.assertEqual(h[t], gap)
                if j % 4:
                    self.assertEqual(h[t], (0, 2, 4, 2)[j % 4])
                else:
                    self.assertGreaterEqual(h[t], 5)
                for age in range(gap):
                    self.assertEqual(h[(width - 1 - t - age) % p], age + 1)

    def test_degree(self):
        for p in list(range(1, 2001)) + [4620, 13860, 30030]:
            self.assertEqual(pair_degree(p), cover_cost(p), p)
        for p in list(range(1, 2001)) + [4620, 13860, 4692]:
            bound = triple_degree(p)
            self.assertGreaterEqual(bound, pair_degree(p), p)
            exact = cover_cost(p, 3)
            self.assertLessEqual(bound, exact, p)
            components = [q ** k for q, k in factor_integer(p).items()]
            if len([v for v in components if v != 2]) <= 4:
                self.assertEqual(bound, exact, p)

    def test_mixed(self):
        for width in range(2, 16):
            h = heads(width)
            p = len(h)
            for a, b in product(range(1, p), repeat=2):
                t = witness(h, a, b)
                self.assertLessEqual(t, width - 2)
                self.assertNotEqual(h[t] + h[(t + a + b) % p],
                                    h[(t + a) % p] + h[(t + b) % p])

    def test_actual_orders(self):
        for width in range(1, 31):
            h = heads(width)
            p = len(h)
            data = cyclic_rank_over_rationals(h)
            self.assertGreaterEqual(data['rank'], 1 + pair_degree(p))
            self.assertGreaterEqual(data['rank'], 1 + triple_degree(p))
            orders = [r['order'] for r in data['orders'] if r['dimension']]
            full = [q ** k for q, k in factor_integer(p).items()]
            for a, b, c in product(full, repeat=3):
                self.assertTrue(any(d % a == d % b == d % c == 0 for d in orders))
            for base in [2, 3, 6, 10, 12, 16]:
                power = base
                while power < p:
                    power *= base
                # Number of distinct powers of the surviving frequencies.
                exponents = {power * j * (p // d) % p for d in orders
                             for j in range(d) if gcd(j, d) == 1}
                self.assertGreaterEqual(len(exponents), digit_bound(p, base))

    def test_examples(self):
        self.assertEqual(pair_degree(2), 1)
        self.assertEqual(pair_degree(60), 16)
        self.assertEqual(pair_degree(4692), 504)
        self.assertEqual(triple_degree(4692), 1408)
        self.assertEqual(digit_bound(4692), 705)
        self.assertEqual(digit_bound(201661), 201661)
        self.assertEqual(digit_bound(439822), 219911)
        with self.assertRaises(ValueError):
            pair_degree(0)
        with self.assertRaises(ValueError):
            digit_bound(10, 1)
        with self.assertRaises(ValueError):
            witness((3, 2, 1, 2, 1), 0, 2)


if __name__ == '__main__':
    unittest.main()
