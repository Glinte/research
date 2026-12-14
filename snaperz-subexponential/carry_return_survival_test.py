import unittest

from carry_return_survival import certificate
from height_rows import branch, zero_step


class SurvivalTests(unittest.TestCase):
    def test_potential(self):
        self.assertEqual(certificate(),
                         ((0, None), (21, -1), (116, 0), (248, 0), (512, 1)))

    def test_both_copies(self):
        for choices in range(2):
            columns = list(branch(650, choices))
            for i, a in enumerate(columns[:-8]):
                d = len(a)
                if i < 1 or len(columns[i+1]) != 2*d:
                    continue
                cuts = tuple(range(2*d+1))
                for c in columns[1:i+1]:
                    cuts, _ = zero_step(c, cuts)
                old = [l < r for l, r in zip(cuts, cuts[1:])]
                self.assertEqual(old[:d], old[d:])
                drives = []
                for c in columns[i+1:i+9]:
                    cuts, w = zero_step(c, cuts)
                    drives.append(w)
                self.assertEqual(drives[::2], drives[1::2])
                for j in range(d):
                    self.assertNotEqual(drives[0][j], drives[0][j+d])
                    self.assertLessEqual(drives[2][j], drives[0][j])
                new = [l < r for l, r in zip(cuts, cuts[1:])]
                both = sum(new[j] and new[j+d] for j in range(d))
                self.assertLessEqual(6*both, d)
                self.assertLessEqual(sum(new), sum(old[:d])+both)


if __name__ == "__main__":
    unittest.main()
