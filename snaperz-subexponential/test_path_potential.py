from itertools import product
from random import Random
from unittest import TestCase

from facilitated_sweep import gaps, layers, scheduled
from path_potential import Features, Span, layer_rows, readout, synthesize
from snaperz import reference_count, states


def full(n):
    return Features({0: 1}, lambda i, m, z, q: [(q*(n+1)+z, 1)])


def random_features(rng, n, width):
    weights = {(i, z, q): [(rng.randrange(width), rng.randrange(-8, 9)) for _ in range(3)]
               for i in range(n) for z in range(n+1) for q in range(width)}
    return Features({q: rng.randrange(8) for q in range(width)},
                    lambda i, m, z, q: weights[i, z, q])


def evaluate(row, x, modulus):
    return sum(v*x.get(j, 0) for j, v in row.items()) % modulus


class PathPotentialTest(TestCase):
    def test_module(self):
        rng = Random(4353)
        for bits in (1, 2, 3, 4):
            m = 1 << bits
            for _ in range(100):
                rows = [{j: rng.randrange(-m, m+1) for j in range(-1, 3)}
                        for _ in range(rng.randrange(1, 7))]
                space = Span(bits)
                for row in rows:
                    space.add(row)
                solution = space.solve()
                if solution is None:
                    self.assertFalse(any(all((b[0]*r[0]+b[1]*r[1]+b[2]*r[2]-r[-1]) % m == 0
                                             for r in rows) for b in product(range(m), repeat=3)))
                else:
                    for row in rows:
                        self.assertEqual(evaluate(row, solution, m), row[-1] % m)
        # 2x+y=0, 2y=2 is impossible modulo 4.
        space = Span(2)
        space.add({1: 2, 0: 1})
        space.add({0: 2, -1: 2})
        self.assertIsNone(space.solve())
        with self.assertRaises(ValueError):
            Span(0)

    def test_simultaneous_spans(self):
        rng = Random(251)
        for n in range(1, 8):
            model = random_features(rng, n, 5)
            bits = 5
            m = 1 << bits
            for phase, layer in enumerate(layers(n)):
                compiled = list(layer_rows(n, phase, model, bits))
                literal = []
                for x in states(n):
                    z = gaps(x)
                    y = scheduled(z, layer)
                    literal.append((y != z, z[-1] == 1, model.evaluate(z, m), model.evaluate(y, m)))
                # Each side satisfies every homogeneous equation of the other.
                for source, target in [(compiled, literal), (literal, compiled)]:
                    for active, terminal, left, right in target:
                        system = Span(bits)
                        for j in range(5):
                            for side, vector in enumerate((left, right)):
                                eq = {i: row[side+2].get(j, 0) for i, row in enumerate(source)
                                      if row[:2] == (active, terminal)}
                                eq[-1] = vector.get(j, 0)
                                system.add(eq)
                        self.assertIsNotNone(system.solve())

    def test_synthesis(self):
        for n in range(1, 10):
            self.assertEqual(readout(n, full(n)), reference_count(n))
        constant = Features({0: 1}, lambda i, m, z, q: [(0, 1)])
        self.assertIsNone(readout(7, constant))
        with self.assertRaises(ValueError):
            readout(0, constant)

    def test_values(self):
        n = 7
        model = full(n)
        for bits in (1, 2, 7, 2*n+1):
            m = 1 << bits
            solution = synthesize(n, model, bits)
            self.assertIsNotNone(solution)

            def outputs(z, phase):
                key, = model.evaluate(z, m)
                return tuple(solution.get(4*key+2*phase+t, 0) for t in (0, 1))

            root = (0,)*(n-1)+(n,)
            answer = reference_count(n)
            value = (2*(answer["period"]-1)+answer["epsilon"]) % m
            self.assertEqual(outputs(root, 0), (value, 1))
            for x in states(n):
                z = gaps(x)
                for phase, layer in enumerate(layers(n)):
                    other = scheduled(z, layer)
                    f, g = outputs(z, phase)
                    if z == other:
                        self.assertEqual(f, phase*(z[-1] == 1)*g)
                    else:
                        h, s = outputs(other, 1-phase)
                        self.assertEqual((f, g), ((h+2*s) % m, s))
