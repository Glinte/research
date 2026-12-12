import unittest

from controlled_peak import positions
from cut_reflection import triangle
from fuss_sweep import sweep as fuss, words
from local_score_obstruction import sector
from orbit_lift_diagonal import (
    contacts, decode, encode, remove_or_sweep, root_erasure_table,
)
from snaperz import states, sweep


def erase(x):
    y = sweep(x)
    return (y[:-1], True) if y[-1] else (y, False)


class DiagonalEraser(unittest.TestCase):
    def test_double_positions(self):
        for m in range(1, 8):
            for w in words(m, 2):
                d = tuple(a for b in w for a in (b, b))
                f = fuss(w, 2)
                e = tuple(a for j, b in enumerate(w)
                          for a in (b, b+int(j+1 == m or b < w[j+1])))
                self.assertEqual(fuss(d, 1), e)
                self.assertEqual(fuss(e, 1), tuple(a for b in f for a in (b, b)))

    def test_all_states(self):
        for n in range(1, 10):
            for x in states(n):
                y, deleted = erase(x)
                for k in (1, 2):
                    if k == 2 and sector(x) != 1:
                        with self.assertRaises(ValueError):
                            encode(x, k)
                        continue
                    w = encode(x, k)
                    self.assertEqual(decode(w, k), x)
                    after = y if k == 1 or not y else erase(y)[0]
                    self.assertEqual(remove_or_sweep(w, k), (encode(after, k), deleted))
                    closed = sweep(x) if k == 1 else sweep(sweep(x))
                    self.assertEqual(encode(closed, k), fuss(w, k))

    def test_contact_codes(self):
        for n in range(1, 9):
            for x in states(n):
                current, events = x, []
                for t in range(1, 65):
                    current, deleted = erase(current)
                    if deleted:
                        events.append(t)
                    if not current:
                        break
                for k in (1, 2):
                    if k == 2 and sector(x) != 1:
                        continue
                    result = contacts(encode(x, k), k, 64//k)
                    if result is None:
                        self.assertTrue(current)
                    else:
                        self.assertEqual(events, [t for t in result["code"] if t <= 64])
                        self.assertEqual(result["code"][-1], n+k*result["elapsed"])

    def test_root_diagonal(self):
        for m in (1, 2, 4, 17, 100):
            root = (2*m,)+(0,)*(2*m-1)
            self.assertEqual(encode(root, 2), tuple(range(m)))
            self.assertEqual(positions(triangle(root))[::2], tuple(range(m)))
            self.assertEqual(contacts(tuple(2*i for i in range(m)), 2, 0)["code"],
                             tuple(range(1, 2*m+1)))
        self.assertIsNone(contacts((0, 0), 2, 0))
        self.assertEqual(contacts((), 1, 0), {"elapsed": 0, "code": ()})

    def test_simultaneous_marker_table(self):
        for limit in (0, 7, 11, 225, 1161):
            table = root_erasure_table(35, limit)
            for m, result in enumerate(table, 1):
                own = contacts(tuple(range(m)), 2, limit)
                self.assertEqual(result, None if own is None else own["code"][-1])
        for m, result in enumerate(table[:32], 1):
            root = (2*m,)+(0,)*(2*m-1)
            t = 0
            while root:
                root, _ = erase(root)
                t += 1
            self.assertEqual(result, t)
        self.assertEqual(table[:5], (2, 6, 14, 16, 32))
        self.assertEqual(table[31], 2*(32+1161))
        self.assertIsNone(table[32])
