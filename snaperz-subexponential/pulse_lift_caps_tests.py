import unittest

from depth_layers import capped_inverse
from pulse_lift_caps import (
    Visit, certificate, contact, erode, first_return, heights, inverse_prefix,
    next_record, step,
)
from snaperz import states


def literal(r, u, cap):
    target = (1,)*r
    x = target+u
    t = v = 0
    while True:
        t += 1
        x = step(x, cap)
        v += x[-1]
        if x[:r] == target:
            return Visit(x[r:], t, v)


class TestCaps(unittest.TestCase):
    def test_inverse(self):
        for n in range(1, 9):
            for x in states(n):
                h = heights(x, n)[1:-1]
                for cap in range(max((1,)+h), n+1):
                    y = heights(step(x, cap), cap)[1:-1]
                    self.assertEqual(capped_inverse(y, cap), h)

    def test_certificate(self):
        for cap in range(2, 81):
            a, b, found = certificate(cap)
            self.assertLess(a, b)
            self.assertEqual(found, {r: contact(r, cap) for r in range(1, 81)
                                    if contact(r, cap)})

    def test_singleton(self):
        for cap in range(1, 9):
            bits = bytes(100)
            for n in range(1, 27):
                bits = next_record(bits, cap)
                x = (1,)*n
                for b in bits:
                    x, expected = erode(x, cap)
                    self.assertEqual(b, expected)

    def test_cap_one(self):
        for n in range(1, 156):
            x = (1,)*n
            for t in range(1, n+1):
                y, b = erode(x, 1)
                if b:
                    break
                x = y
            self.assertEqual(contact(n, 1), t if x == inverse_prefix(n, 1) else 0)

    def test_returns(self):
        for cap in range(1, 19):
            for r in range(1, 17):
                length = contact(r, cap)
                if not length:
                    continue
                x = (1,)*r
                for _ in range(length-1):
                    x = step(x, cap)
                    self.assertEqual(x[-1], 0)
                self.assertEqual(x, inverse_prefix(r, cap))
                for n in range(1, 5):
                    for u in states(n):
                        if max(heights(u, n)) <= cap:
                            self.assertEqual(first_return(r, u, cap), literal(r, u, cap))

    def test_full_head(self):
        for cap in range(1, 19):
            for r in range(1, 17):
                length = contact(r, cap)
                if not length:
                    continue
                h = (cap,)+tuple(range(cap, 0, -1))
                for _ in range(length-1):
                    h = capped_inverse(h, cap)
                u = tuple(1+b-a for a, b in zip((0,)+h, h+(0,)))
                result = first_return(r, u, cap)
                self.assertEqual(result, literal(r, u, cap))
                self.assertEqual(result.steps, length+r+cap-1)
