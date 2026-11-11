import unittest

from arithmetic_return_family import inverse_sweep
from eroding_prefix import erase_step
from snaperz import sweep
from terminal_three_barrier import sharp_witnesses
from terminal_three_erasure import (diagonal_endpoint, erasure_endpoint,
                                     erasure_phase, ordinary_visit_count)


def delete_payload(state):
    result = list(state)
    j = max(i for i, value in enumerate(result) if value)
    result[j] -= 1
    assert result[-1] == 0
    return tuple(result[:-1])


class TerminalThreeErasureTests(unittest.TestCase):
    def test_finite_projection_triangle(self):
        witnesses = [()] + list(sharp_witnesses(70))
        for n in range(2, len(witnesses)):
            full = witnesses[n]
            parent = inverse_sweep(witnesses[n - 1])
            for t in range(n + 1):
                self.assertEqual(delete_payload(full), parent, (n, t))
                full, parent = sweep(full), sweep(parent)

    def test_all_intermediate_erasure_phases(self):
        witnesses = [()] + list(sharp_witnesses(55))
        phases = [[()]]
        for m, source in enumerate(witnesses[1:], 1):
            orbit = [source]
            for _ in range(m):
                orbit.append(sweep(orbit[-1]))
            phases.append(orbit)
        for n, source in enumerate(witnesses[1:], 1):
            current = source
            for t in range(n + 1):
                m, s = erasure_phase(n, t)
                self.assertEqual(current, phases[m][s], (n, t))
                current = erase_step(current)

    def test_endpoints_and_ordinary_visits(self):
        for n, source in enumerate(sharp_witnesses(150), 1):
            ordinary, erasure, visits = source, source, 0
            for _ in range(n):
                ordinary = sweep(ordinary)
                erasure = erase_step(erasure)
                visits += ordinary[-1]
            self.assertEqual(ordinary, diagonal_endpoint(n).materialize())
            self.assertEqual(erasure, erasure_endpoint(n).materialize())
            self.assertEqual(visits, ordinary_visit_count(n))
            self.assertEqual(len(erasure), erasure_phase(n, n)[0])

    def test_huge_compressed_query_and_caps(self):
        n = 10**100 + 17
        endpoint = erasure_endpoint(n)
        self.assertLessEqual(abs(2 * endpoint.width - n), 3)
        self.assertEqual(endpoint.at(0), 1)
        self.assertEqual(endpoint.at(endpoint.width - 1), 1 if endpoint.tail else 0)
        with self.assertRaises(ValueError):
            endpoint.materialize()
        with self.assertRaises(IndexError):
            endpoint.at(endpoint.width)
        for invalid in (-1, 0, True, 1.5):
            with self.assertRaises(ValueError):
                erasure_endpoint(invalid)
        with self.assertRaises(ValueError):
            erasure_phase(5, 6)


if __name__ == '__main__':
    unittest.main()
