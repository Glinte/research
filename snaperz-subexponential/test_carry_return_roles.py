"""Role labels checked directly against particle positions in ordinary rows."""

from functools import partial
import unittest

from carry_return_pooled import Pooled
from carry_return_roles import Role, Roles
from carry_return_strides import Strides
from snaperz import reference_count, states, sweep
from test_carry_return_strides import stripe
from test_carry_return_ties import gaps, particles


def literal(row, back, depth):
    def ports(x, i):
        p = particles(x)
        c = p[i+1]-particles(sweep(x))[i]
        b = p[i+2]-p[i+1] if i+2 < len(p) else 2
        return c, b

    def leading(x, i, diagonal):
        for s in range(depth):
            if ports(x, i+s) != (0, 0):
                return s
            if diagonal:
                x = back[x]
        return depth

    after = gaps(sweep(row))
    values = {}
    for i, a in enumerate(after):
        c, b = ports(row, i)
        if a > 2:
            values['Z', i] = a-2
        now = leading(row, i+1, False) if i+1 < len(after) and ports(row, i+1)[0] == 0 else 0
        old = leading(back[row], i+1, True) if b == 0 else 0
        values[Role(i, min(c, 2), min(b, 3), now, old)] = 1
    return values


class RoleTests(unittest.TestCase):
    def test_all_rows(self):
        for n in range(2, 8):
            back = {sweep(row): row for row in states(n)}
            for d in (0, 1, 3):
                spec = Roles(n, d)
                frames = {row: literal(row, back, d) for row in back}
                for row, current in frames.items():
                    old = frames[back[row]]
                    state = tuple(old.get(k, 0) for k in spec.state_keys)
                    self.assertEqual(tuple(spec.decode(state)[0]), gaps(row))
                    self.assertEqual(spec.terminal(state), int(row[-1] > 0))
                    successor = tuple(current.get(k, 0) for k in spec.state_keys)
                    self.assertEqual(spec.frame(state), (current, successor))
                    if row[0] == n:
                        self.assertEqual(state, spec.initial)
                    for _, law in spec.laws:
                        total = 0
                        for key, offset, f in law:
                            value = (old if offset else current).get(key, 0)
                            total += f(value) if f else value
                        self.assertEqual(total, 0)

    def test_counter(self):
        for n in range(1, 9):
            for d in (0, 2):
                circuit = partial(Roles, depth=d)
                self.assertEqual(Strides(circuit=circuit).packed(n), reference_count(n))
                self.assertEqual(Pooled(128, circuit=circuit).packed(n), reference_count(n))

    def test_shifted_checks(self):
        table = Strides(circuit=Roles)
        table.packed(4)
        spec, w = table.spec, table.words
        frames, row = [], spec.initial
        for _ in range(42):
            current, row = spec.frame(row)
            frames.append(current)
        values = {k: [f.get(k, 0) for f in frames] for k in spec.keys}
        offers = {k: stripe(w, data, 1+i % 3) for i, (k, data) in enumerate(values.items())}
        self.assertEqual(table.agree(frames[0], offers, 42), 42)
        for i, (key, data) in enumerate(values.items()):
            t = 5+i % 32
            broken = data.copy()
            broken[t] ^= 1
            altered = {**offers, key: stripe(w, broken, offers[key].stride)}
            self.assertEqual(table.agree(frames[0], altered, 42), t)

    def test_arity(self):
        for d in range(20):
            spec = Roles(7, d)
            self.assertLessEqual(max(len(law) for _, law in spec.laws), max(10, 4*d+5))


if __name__ == '__main__':
    unittest.main()
