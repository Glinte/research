from itertools import product
import unittest

from crossing_duality import retiming_word
from reflection_products import ReflectionProduct, SnaperzReflectionProduct, merge_residues
from snaperz import sweep


def small_cycle(seed):
    cycle, x = [], seed
    for _ in range(100):
        cycle.append(x)
        x = sweep(x)
        if x == seed:
            return tuple(cycle)
    raise AssertionError('finite test seed exceeded its explicit cap')


def check_torus(periods, shifts):
    model = ReflectionProduct(periods, shifts)
    labels, cycles = {}, []
    for u in product(*(range(p) for p in periods)):
        if u in labels:
            continue
        cycle, v = [], u
        while v not in labels:
            labels[v] = len(cycles)
            cycle.append(v)
            v = tuple((t + 1) % p for t, p in zip(v, periods))
        assert v == u and len(cycle) == model.period
        cycles.append(cycle)
    preserved = []
    for i, cycle in enumerate(cycles):
        u = cycle[0]
        du = tuple((c - t) % p for c, t, p in zip(shifts, u, periods))
        if labels[du] == i:
            preserved.append(i)
    assert model.census()['cycles'] == len(cycles)
    assert model.census()['reversible_cycles'] == len(preserved)
    endpoint_labels = set()
    for rank in range(model.reversible_cycles):
        pair = model.endpoint_pair(rank)
        source, target = pair['source_phases'], pair['target_phases']
        endpoint_labels.add(labels[source])
        assert model.orbit_shift(source, target) == pair['elapsed']
        assert model.rank_reversible_orbit(source) == rank
        assert model.rank_reversible_orbit(target) == rank
        for t in range(1, pair['elapsed']):
            v = model.advance(source, t)
            assert model.reflect(v, pair['source_reflection_phase']) != v
            assert model.reflect(v, pair['source_reflection_phase'] - 1) != v
    assert endpoint_labels == set(preserved)
    for u, label in labels.items():
        if label in endpoint_labels:
            rank = model.rank_reversible_orbit(u)
            assert labels[model.endpoint_pair(rank)['source_phases']] == label
        else:
            try:
                model.rank_reversible_orbit(u)
            except ValueError:
                pass
            else:
                raise AssertionError('exchanged cycle accepted as reversible')
        v = cycles[0][0]
        shift = model.orbit_shift(u, v)
        assert (shift is not None) == (label == 0)
        if shift is not None:
            assert model.advance(u, shift) == v
    return len(labels), len(cycles)


class ReflectionProductTests(unittest.TestCase):
    def test_exhaustive_small_arithmetic_products(self):
        for length in range(1, 4):
            for periods in product((1, 2, 3, 4, 6), repeat=length):
                for shifts in product((0, 1), repeat=length):
                    check_torus(periods, shifts)

    def test_all_small_shift_values(self):
        for periods in ((3, 3, 3), (2, 4, 6), (4, 4), (3, 5)):
            for shifts in product(*(range(p) for p in periods)):
                check_torus(periods, shifts)

    def test_actual_snaperz_product_action_and_clocks(self):
        three = small_cycle((1, 2, 1, 0))
        four = small_cycle((1, 3, 1, 1, 0, 0))
        five = small_cycle((3, 0, 0))
        for separators in (False, True):
            actual = SnaperzReflectionProduct((three, four, five), separators=separators)
            model = actual.arithmetic
            for phases in product(range(3), range(4), range(5)):
                x = actual.join(phases)
                self.assertEqual(sweep(x), actual.join(model.advance(phases, 1)))
                self.assertEqual(retiming_word(x), actual.join(model.reflect(phases)))
                for elapsed in (0, 1, 3, 5, 7, 61):
                    y, visits = x, 0
                    for _ in range(elapsed):
                        visits += y[-1]
                        y = sweep(y)
                    self.assertEqual(y, actual.join(model.advance(phases, elapsed)))
                    self.assertEqual(visits, actual.terminal_visits(phases, elapsed))

    def test_explicit_exchanged_and_reversible_families(self):
        three = small_cycle((1, 2, 1, 0))
        odd_width_three = small_cycle((1, 2, 2, 0, 0))
        four = small_cycle((1, 3, 1, 1, 0, 0))
        for k in (1, 2, 3, 10, 100):
            a = SnaperzReflectionProduct((three,) * k).arithmetic
            self.assertEqual(a.census()['cycles'], 3**(k - 1))
            self.assertEqual(a.reversible_cycles, 1)
            b = SnaperzReflectionProduct((four,) * k).arithmetic
            self.assertEqual(b.census()['cycles'], 4**(k - 1))
            self.assertEqual(b.reversible_cycles, 2**(k - 1))
            for rank in {0, b.reversible_cycles // 2, b.reversible_cycles - 1}:
                self.assertEqual(b.rank_reversible_orbit(b.endpoint_pair(rank)['target_phases']), rank)
        incompatible = SnaperzReflectionProduct((four, odd_width_three, four)).arithmetic
        self.assertEqual(incompatible.census(),
                         dict(states=48, period=12, cycles=4, reversible_cycles=0, exchanged_cycle_pairs=2))

    def test_huge_supplied_periods_and_crt(self):
        p = (2**200, 2**123, 3**120, 5**90)
        model = ReflectionProduct(p, (0, 0, 0, 0))
        self.assertEqual(model.reversible_cycles, 2)
        for rank in (0, 1):
            pair = model.endpoint_pair(rank)
            self.assertEqual(pair['elapsed'], model.period // 2)
            self.assertEqual(model.rank_reversible_orbit(model.advance(pair['source_phases'], 10**100)), rank)
        self.assertIsNone(merge_residues(((0, 2), (1, 4))))
        self.assertEqual(merge_residues(((1, 4), (3, 6))), (9, 12))

    def test_invalid_certificates(self):
        for periods, shifts in (((), ()), ((0,), (0,)), ((True,), (0,)), ((2,), (0, 1))):
            with self.assertRaises(ValueError):
                ReflectionProduct(periods, shifts)
        two = small_cycle((1, 1))
        with self.assertRaises(ValueError):
            SnaperzReflectionProduct((two, two))
        with self.assertRaises(ValueError):
            SnaperzReflectionProduct((two[:1],))
        with self.assertRaises(ValueError):
            ReflectionProduct((2, 2), (0, 1)).endpoint_pair(0)
        with self.assertRaises(ValueError):
            SnaperzReflectionProduct((two,), separators=1)


if __name__ == '__main__':
    unittest.main()
