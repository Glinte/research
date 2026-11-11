from collections import Counter
import unittest

from contact_lattice import ContactLattice, contact_row
from contact_smith import determinant, smith, verify
from particle_contact_transfer import particle_graph
from particle_pump_audit import scalar_erasure, scalar_orbit
from period21_contact_torsion import contact_matrix, decode, finite_histories
from period21_normal_form import catalogue


class ContactTorsionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cat = catalogue()

    def test_explicit_full_rank_parity_invariant(self):
        source = (1, 1, 2, 2, 0, 0, 1, 2, 0, 1, 1, 1, 1, 2, 0, 2, 0)
        orbit = scalar_orbit(source, Counter())
        self.assertEqual(len(orbit), 21)
        self.assertEqual(scalar_erasure(source, Counter()), 55)
        lattice = ContactLattice(17)
        for state in orbit:
            row = contact_row(state)
            self.assertEqual(sum((row >> (k - 1)) & 1 for k in (2, 6, 9, 16)) % 2, 1)
            lattice.add(row)
        self.assertEqual((lattice.rank, lattice.index), (17, 2))

    def test_torsion_orders_eight_and_twenty(self):
        for index, order in ((1, 20), (65, 8)):
            matrix = contact_matrix(self.cat.finite_profiles[index])
            cert = smith(matrix)
            self.assertTrue(verify(matrix, cert))
            self.assertEqual((cert['rank'], cert['free_rank'], cert['torsion']), (21, 1, [order]))

    def test_single_block_removes_the_seed_torsion(self):
        for index in (1, 90):
            pump = self.cat.pumps[index]
            first = smith(contact_matrix(pump.head + pump.tail))
            second = smith(contact_matrix(pump.head + pump.block + pump.tail))
            self.assertEqual(first['torsion'], [2])
            self.assertEqual(second['torsion'], [])
            self.assertEqual(second['rank'], 21)

    def test_common_minor_and_rank_exception(self):
        profiles = (self.cat.head + self.cat.block)[:23]
        indices = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 15, 16, 17, 18, 20, 21, 22)
        minor = [[int(profiles[j][0][t] == 1) for j in indices] for t in range(21)]
        self.assertEqual(determinant(minor), 1)
        cert = smith(contact_matrix(self.cat.finite_profiles[44]))
        self.assertEqual((cert['rank'], cert['free_rank'], cert['torsion']), (20, 1, []))
        pump = self.cat.pumps[77]
        cert = smith(contact_matrix(pump.head + pump.tail))
        self.assertEqual((cert['rank'], cert['free_rank'], cert['torsion']), (20, 3, []))

    def test_weighted_raw_path_enumeration(self):
        for period in (1, 2, 5, 6, 14):
            graph = particle_graph(period)
            histories = list(finite_histories(graph))
            states = {decode(profiles) for profiles in histories}
            self.assertEqual(len(states), len(histories))
            counts = Counter(map(len, states))
            self.assertEqual([1] + [counts[n] for n in range(1, max(counts) + 2)],
                             graph.counts(max(counts) + 1))
        with self.assertRaises(RuntimeError):
            list(finite_histories(particle_graph(5), max_paths=1))


if __name__ == '__main__':
    unittest.main()
