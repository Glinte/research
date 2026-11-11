import unittest

from contact_lattice import ContactLattice, contact_row
from period21_erodible import (certificate, erasure_clock, family, history,
                              verify_certificate, verify_erasure_reduction)
from scalar_counter import _advance


class Period21Tests(unittest.TestCase):
    def test_finite_certificate_and_tampered_control(self):
        self.assertEqual(verify_certificate()['local_phase_checks'], 714)
        data = certificate()
        h, q = data['block'][0]
        altered = list(q)
        altered[0] = 1 if q[0] != 1 else 0
        data['block'] = ((h, tuple(altered)),) + data['block'][1:]
        with self.assertRaises(ValueError):
            verify_certificate(data)

    def test_independent_sweeps_contacts_and_erasure(self):
        for k in (0, 1, 2, 3, 10):
            expected = history(k)
            source = family(k)
            self.assertEqual(expected[0], source)
            self.assertEqual(len(set(expected)), 21)
            x, contacts = list(source), 0
            for phase in expected:
                self.assertEqual(tuple(x), phase)
                contacts |= contact_row(x)
                _advance(x)
            self.assertEqual(tuple(x), source)
            self.assertEqual(contacts, (1 << len(source)) - 1)
            for _ in range(10000):
                if not x:
                    break
                _advance(x)
                if x[-1]:
                    self.assertEqual(x.pop(), 1)
            self.assertFalse(x)

    def test_contact_conjecture_counterexample(self):
        matrix = ContactLattice(35)
        for phase in history(1):
            matrix.add(contact_row(phase))
        self.assertEqual(matrix.rank, 21)
        self.assertFalse(matrix.is_full_integer_lattice)

    def test_uniform_erasure_reduction(self):
        data = verify_erasure_reduction()
        for k in (1, 2, 4):
            smaller = history(k - 1)
            for phase, source in enumerate(history(k)):
                x, deletions = list(source), 0
                for _ in range(data['block']['delays'][phase]):
                    _advance(x)
                    if x[-1]:
                        self.assertEqual(x.pop(), 1)
                        deletions += 1
                self.assertEqual(deletions, 21)
                self.assertEqual(tuple(x), smaller[12])
        for k in (0, 1, 3):
            for phase, source in enumerate(history(k)):
                x, elapsed = list(source), 0
                while x and elapsed < 10000:
                    _advance(x)
                    elapsed += 1
                    if x[-1]:
                        x.pop()
                self.assertFalse(x)
                self.assertEqual(elapsed, erasure_clock(k, phase))
        self.assertEqual(erasure_clock(10**100), 63 * 10**100 + 37)


if __name__ == '__main__':
    unittest.main()
