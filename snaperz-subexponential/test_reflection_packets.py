import unittest

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from defect_front import front
from peak_gap_portal import terminal_return
from reflection_bridge import contact_reflection_diagonal
from reflection_packets import center, label_of_center, peak, second_fixed_point, slots, terminal
from reverse_erasure import dual, record
from snaperz import sweep
from wall_reflection import source


class TestReflectionPackets(unittest.TestCase):
    def test_literal_gaps_and_clocks(self):
        for n in range(4, 33):
            distinct = set()
            for label in range(1 << len(slots(n))):
                y = peak(n, label)
                r = label.bit_count()
                x = center(n, label)
                self.assertEqual(contact_reflection_diagonal(x), x)
                self.assertEqual(label_of_center(x), label)
                if n % 2 == 0:
                    self.assertIsNone(front(x))
                f = b = x
                for t in range(n-1+r):
                    if t == r:
                        self.assertEqual(f, y)
                    self.assertEqual((f[-1], b[-1]), (0, 0))
                    f, b = sweep(f), inverse_sweep(b)
                self.assertEqual(b[-1], 1)
                self.assertEqual(f, terminal(n, label))
                self.assertEqual(f[-2:], (1, 1))
                self.assertEqual(contact_reflection_diagonal(f), b)
                self.assertNotIn(f, distinct)
                distinct.add(f)
                v, clock = second_fixed_point(n, label)
                self.assertEqual(terminal_return(dual(v), 2), (v, clock))
                self.assertEqual(clock, 2*(n-1+r)-1)
                self.assertEqual(sweep(b), dual(v)+(2, 0))

    def test_inverse_code(self):
        for n in range(4, 39):
            for label in range(1 << len(slots(n))):
                x = peak(n, label)
                chosen = [4*j for i, j in enumerate(slots(n)) if label >> i & 1]
                waits = 0
                for i in range(n):
                    if i % 4 == 0:
                        self.assertEqual(x[i], n-2*len(chosen)+waits-i)
                    if i in chosen:
                        self.assertEqual(x[i+1:i+3], (1, 1))
                        self.assertEqual(x[i-3:i], (1, 1, 0))
                        x = inverse_sweep(inverse_sweep(x))
                        self.assertEqual(x[i+1:i+3], (0, 0))
                        waits += 2
                    if i < n-1:
                        self.assertFalse(x[-1])
                        self.assertEqual(x[i+1], 0)
                        x = inverse_sweep(x)
                self.assertEqual(x[-1], 1)
                y = terminal(n, label)
                times = tuple(2*sum(j > i for j in chosen) for i in reversed(range(n)))
                self.assertEqual(record(y, waits), times)

    def test_fixed_section_and_special_wall(self):
        for n in (24, 40, 56, 120, 184):
            label = 1 << (len(slots(n))-2)
            self.assertEqual(center(n, label), source(n))
        for n in (32, 63, 72, 131):
            for section in (1, 16, 17, n//2, n-1):
                label = (1 << len(slots(n, section)))-1
                y = peak(n, label, section)
                self.assertGreater(y[0], section)
                self.assertEqual(y[1:section+1], (0,)*section)
                x = center(n, label, section)
                self.assertEqual(label_of_center(x, section), label)
                z = y
                for _ in range((y[0]-1)//2):
                    z = sweep(z)
                self.assertEqual(retiming_word(z), sweep(z) if n % 2 == 0 else z)

    def test_invalid(self):
        self.assertIsNone(label_of_center((1,)*8))
        for args in ((3, 0), (12, -1), (12, 4), (14, 1, 14), (22, True)):
            with self.assertRaises(ValueError):
                peak(*args)
