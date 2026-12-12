import unittest

from clock_lift_doublings import prime
from height_queue import triangular
from height_runs import column, counts, run
from snaperz import states


def paired(n):
    if not n:
        yield ()
    for i in range(1, n+1):
        for suffix in paired(n-i):
            yield prime(i)+suffix


class HeightRunTests(unittest.TestCase):
    def test_columns(self):
        for n in range(1, 9):
            for x in states(n):
                b = (0,)*11
                rows = [(0,)+tuple(i-sum(x[-i:]) for i in range(1, n))]
                for _ in range(10):
                    rows.append(triangular(rows[-1]))
                for i in range(1, n):
                    b = column(b, rows[0][i])
                    self.assertEqual(b, tuple(row[i] for row in rows))

    def test_extinction(self):
        self.assertEqual(list(counts(4, 8, k=0)), [1, 1, 2, 2, 1, 1, 1, 0])
        self.assertEqual(list(counts(20, 17)), [
            2, 5, 11, 28, 76, 255, 869, 334, 1074, 3435, 11625, 513,
            19, 56, 71, 241, 0])
        self.assertEqual(list(counts(13, 28, paired=True)), [
            1, 2, 5, 5, 14, 42, 132, 326, 1073, 822, 2773, 394, 911,
            3034, 1354, 355, 435, 955, 230, 47, 52, 21, 32, 91, 258, 574, 233, 0])

    def test_sharpness(self):
        x = sum(((1,) if i == 1 else (2,)+(1,)*(i-2)+(0,)
                 for i in (3, 4, 5, 1, 3, 1, 1, 2, 2, 1, 1, 1, 1, 4, 2, 2, 4)), ())
        self.assertEqual(run(x), 19)
        self.assertEqual(max(run(x) for m in range(14) for x in paired(m)), 12)
        self.assertEqual(run(prime(2)*3+prime(1)*3+prime(2)), 12)
        self.assertEqual(run((1,)*11), 3)
        self.assertEqual(max(run((1,)*n) for n in range(8)), 3)


if __name__ == '__main__':
    unittest.main()
