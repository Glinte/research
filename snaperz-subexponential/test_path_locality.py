from csv import DictReader
from itertools import product
from pathlib import Path
from unittest import TestCase

from facilitated_sweep import gaps, layers, scheduled
from parity_layers import flips
from path_locality import endpoint, endpoint_vertex, nonempty, root_vertex
from snaperz import states


class PathLocalityTest(TestCase):
    def check_dependence(self, table, size):
        seen = set()
        for i in range(size):
            affected = set()
            for bits, row in table.items():
                changed = table[bits[:i]+(1-bits[i],)+bits[i+1:]]
                affected.update(j for j, (v, w) in enumerate(zip(row, changed)) if v != w)
            self.assertTrue(affected)
            self.assertTrue(seen.isdisjoint(affected))
            seen.update(affected)

    def test_root(self):
        for n in range(1, 33):
            size = (n-1)//4
            table = {}
            for bits in product(range(2), repeat=size):
                word = root_vertex(n, bits)
                ones = parity = 0
                for j in range(2*n):
                    ones += word >> j & 1
                    self.assertGreaterEqual(2*ones, j+1)
                    parity |= (ones % 2) << j
                self.assertEqual(ones, n)
                change = flips(parity, n % 2, (1 << (2*n-1))-1)
                self.assertEqual(bool(change), any(bits))
                image = parity ^ change
                table[bits] = tuple(value >> j & 1
                                    for value in (word, parity, image, image ^ (image << 1))
                                    for j in range(2*n))
            self.check_dependence(table, size)

    def test_endpoint(self):
        for n in range(1, 9):
            for x in states(n):
                z = gaps(x)
                for phase, layer in enumerate(layers(n)):
                    if scheduled(z, layer) != z:
                        continue
                    size = len(nonempty(z, phase))
                    table = {}
                    for bits in product(range(2), repeat=size):
                        row = endpoint_vertex(z, phase, bits)
                        other = scheduled(row, layer)
                        self.assertEqual(other != row, any(bits))
                        self.assertEqual(sum(row), n)
                        self.assertTrue(all(sum(row[:j]) <= j for j in range(n)))
                        table[bits] = tuple((w[j], sum(w[:j])) for w in (row, other)
                                            for j in range(n))
                    self.check_dependence(table, size)
        self.assertEqual([len(nonempty(*endpoint(n))) for n in range(27, 38)],
                         [2, 2, 4, 1, 2, 1, 5, 7, 5, 3, 5])

    def test_saved_endpoints(self):
        root = Path(__file__).parent
        with (root / "data/pulses-12gt.csv").open() as f:
            given = {int(r["length"]): int(r["pulses"]) for r in DictReader(f)}
        with (root / "results/path-endpoints.csv").open() as f:
            table = list(DictReader(f))
        widths = list(range(1, 70)) + list(range(70, 99, 2))
        self.assertEqual([int(row["n"]) for row in table], widths)
        for n, row in zip(widths, table):
            z = tuple(map(int, row["gaps"].split()))
            p, e, d = (int(row[key]) for key in ("period", "epsilon", "pairs"))
            phase = (p-1) % 2
            self.assertEqual((len(z), sum(z)), (n, n))
            self.assertTrue(all(v >= 0 and sum(z[:i]) <= i for i, v in enumerate(z)))
            self.assertEqual(scheduled(z, layers(n)[phase]), z)
            self.assertEqual(e, phase * (z[-1] == 1))
            self.assertEqual(d, len(nonempty(z, phase)))
            self.assertEqual((1+e)*p-n+1-given[n], 1010 if n == 94 else 0)
            if n <= 24:
                self.assertEqual(endpoint(n), (z, phase))
