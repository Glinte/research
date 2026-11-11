import unittest

from contact_lattice import ContactLattice, contact_row
from period21_erodible import certificate, family, history, verify_certificate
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


if __name__ == '__main__':
    unittest.main()
