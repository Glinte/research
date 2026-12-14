from itertools import product
from math import gcd
from unittest import TestCase

from arithmetic_return_family import inverse_sweep
from mass_kernel_tape import (
    completions, decode, encode, inverse_bits, observe, packed, registers, restore, rotate,
)
from snaperz import reference_count, states


class TapeTest(TestCase):
    def test_selective_rotation(self):
        for m in range(1, 11):
            for bits in product('01', repeat=m):
                if '0' not in bits:
                    continue
                ids = [i for i in range(m) if bits[i-1] == '0']
                out = list(bits)
                for i, j in zip(ids, ids[1:]+ids[:1]):
                    out[i] = bits[j]
                self.assertEqual(rotate(''.join(bits)), ''.join(out))

    def test_inverse(self):
        for n in range(1, 10):
            for row in states(n):
                y = encode(inverse_sweep(row))
                w = encode(row)
                self.assertEqual(decode(w), row)
                self.assertEqual(rotate('0'+w), y+'0')
                self.assertEqual(inverse_bits(int(w, 2)), int(y, 2))
        for n in range(1, 31):
            self.assertEqual(packed(n), reference_count(n))

    def test_causal_observations(self):
        rules = [lambda prefix: prefix.count('1') % 2,
                 lambda prefix: int(prefix.endswith('0')),
                 lambda prefix: 1]
        for n in range(1, 8):
            rows = set(states(n))
            choices = list(rules)
            if n <= 4:
                choices += list(product(range(2), repeat=2*n))
            for policy in choices:
                words = {observe(x, policy): x for x in rows}
                self.assertEqual(set(map(decode, words)), rows)
                for w, x in words.items():
                    self.assertEqual(restore(w, policy), x)
            if n <= 4:
                for p in product('01?', repeat=2*n):
                    expected = sum(all(a in (b, '?') for a, b in zip(p, word))
                                   for word in words)
                    self.assertEqual(completions(''.join(p)), expected)

    def test_register_windows(self):
        for n in range(1, 8):
            m = 2*n+1
            pending = set(states(n))
            while pending:
                x = pending.pop()
                rows = [x]
                y = inverse_sweep(x)
                while y != x:
                    pending.remove(y)
                    rows.append(y)
                    y = inverse_sweep(y)
                p = len(rows)
                period = m*p//gcd(m, p)
                z = '0'+encode(x)
                column = []
                for t in range(period):
                    column.append(registers(z)[0])
                    z = rotate(z)
                self.assertEqual(z, '0'+encode(x))
                w = ''.join(column)
                for i in range(0, period, m):
                    self.assertEqual(w[i:i+m], observe(rows[i % p], (1,)*(m-1))+'0')
                cyclic = w*3
                self.assertEqual(len({cyclic[i:i+2*m-1] for i in range(period)}), period)
