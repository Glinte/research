import itertools
import unittest

from scalar_counter import _advance
from snaperz import states, sweep
from arithmetic_return_family import Family
from unimodal_return_kernel import Kernel, PowerOracle, certify_kernel, raw_return, count_canonical
from unimodal_kernel_classification import (classified_kernel, classification_certificate,
                                           all_one_terminal_return)


def replay_return(kernel, reduced):
    r = kernel.removed
    a = [reduced[0]+r]+[0]*r+list(reduced[1:])
    visits = 0
    for t in range(1, 10001):
        visits += a[-1]
        _advance(a)
        if a[0] >= r+1 and not any(a[1:r+1]):
            return tuple([a[0]-r]+a[r+1:]), t, visits
    raise AssertionError('reference return cap exhausted')


class UnimodalKernelTests(unittest.TestCase):
    def test_kernel_certification(self):
        for r in range(1, 49):
            result = certify_kernel(r, 1000)
            self.assertEqual(result['status'] == 'certified', classified_kernel(r) is not None)
        self.assertEqual(certify_kernel(16, 435)['status'], 'contact_limit')
        self.assertEqual(certify_kernel(5, 10)['failed_fall'], 1)

    def test_classification_certificate(self):
        certificate = classification_certificate()
        self.assertEqual(set(certificate['all_width_result']), {1, 2, 3, 4, 8, 16})
        last = certificate['repeated_block_steps'][-1]
        for h in range(2, 7):
            a = [1]*(16*h+1)
            for _ in range(443):
                _advance(a)
            expected = last['prefix']+last['bulk']*(h-2)+last['suffix']
            self.assertEqual(tuple(a), expected)
            _advance(a)
            self.assertEqual(a[-8:], [1]+[0]*7)

    def test_all_small_canonical_returns(self):
        for r in (1, 2, 3, 4, 8, 16):
            k = classified_kernel(r)
            for m in range(1, 5):
                for x in states(m):
                    edge = raw_return(k, x)
                    self.assertEqual((edge['endpoint'], edge['clock'], edge['terminal_sum']),
                                     replay_return(k, x))

    def test_all_one_terminal_returns(self):
        for n in range(1, 97):
            answer = all_one_terminal_return(n)
            a, visits = [1]*n, 0
            for t in range(1, answer.clock+1):
                visits += a[-1]
                _advance(a)
                self.assertEqual(bool(a[-1]), t == answer.clock)
            self.assertEqual(answer.materialize(n), tuple(a))
            self.assertEqual(visits, 1)
        huge = all_one_terminal_return(10**100)
        self.assertEqual(huge.clock, 436)
        self.assertEqual(huge.at(huge.width-1), 1)
        self.assertEqual(sum(huge.prefix)+sum(huge.block)*huge.copies+sum(huge.suffix), huge.width)
        with self.assertRaises(ValueError):
            huge.materialize(1000)

    def test_non_catalan_suffixes(self):
        for r in (1, 2, 4, 16):
            for x in ((2,), (7,), (2, 4), (1, 0, 3), (4, 2, 0, 1)):
                edge = raw_return(classified_kernel(r), x)
                self.assertEqual((edge['endpoint'], edge['clock'], edge['terminal_sum']),
                                 replay_return(classified_kernel(r), x))

    def test_normalized_arithmetic_family(self):
        for r in (1, 2, 3, 4, 8, 16):
            kernel = classified_kernel(r)
            family = Family(*kernel.family)
            oracle = PowerOracle()
            for m in range(1, 6):
                for x in states(m):
                    shifted, _ = oracle.power(x[1:], r-1)
                    expected, clock = family.step((x[0],)+shifted)
                    edge = raw_return(kernel, x, oracle)
                    normalized_tail, _ = oracle.power(edge['endpoint'][1:], r-1)
                    self.assertEqual((edge['endpoint'][0],)+normalized_tail, expected)
                    self.assertEqual(edge['clock'], clock)

    def test_power_and_injection_sums(self):
        for width in range(1, 4):
            for x in itertools.product(range(3), repeat=width):
                for count in (0, 1, 2, 7, 31):
                    a, va, j, vj = x, 0, x, 0
                    for _ in range(count):
                        va += a[-1]; a = sweep(a)
                        vj += j[-1]; j = sweep((j[0]+1,)+j[1:])
                    oracle = PowerOracle()
                    self.assertEqual(oracle.power(x, count), (a, va))
                    self.assertEqual(oracle.inject(x, count), (j, vj))

    def test_modular_period_and_counter(self):
        for r in (1, 2, 3, 4, 8, 16):
            k = classified_kernel(r)
            for m in range(1, 6):
                result = count_canonical(k, m)
                n = r+m
                a, root = [n]+[0]*(n-1), (n,)+(0,)*(n-1)
                p, v = 0, 0
                while True:
                    v += a[-1]; _advance(a); p += 1
                    if tuple(a) == root:
                        break
                self.assertEqual((result['period'], result['terminal_visits']), (p, v))
                if m == 3:
                    self.assertEqual(p, k.three_cell_period())

    def test_enormous_head(self):
        a, k = 10**100, classified_kernel(16)
        edge = raw_return(k, (a,))
        self.assertEqual(edge, {'endpoint': (a,), 'clock': a+466,
                               'terminal_sum': a*(a-1)//2+436*a})
        oracle = PowerOracle(sweep_limit=1000)
        edge = raw_return(k, (a, 0, 0, 0), oracle)
        state = [1]*19+[a-3]
        visits = (a-3)*(a-4)//2
        for _ in range(451):
            visits += state[-1]; _advance(state)
        self.assertEqual(tuple([state[0]-16]+state[17:]), edge['endpoint'])
        self.assertEqual(visits, edge['terminal_sum'])
        self.assertLess(oracle.spent, 500)

    def test_limits_and_validation(self):
        with self.assertRaises(ValueError):
            classified_kernel(True)
        with self.assertRaises(ValueError):
            Kernel(0, 1)
        with self.assertRaises(ValueError):
            raw_return(classified_kernel(1), (0, 1))
        with self.assertRaises(RuntimeError):
            raw_return(classified_kernel(16), (4, 0, 0, 0), PowerOracle(sweep_limit=0))
        partial = count_canonical(classified_kernel(16), 3, return_limit=1)
        self.assertEqual(partial['status'], 'return_limit')
        self.assertNotIn('period', partial)


if __name__ == '__main__':
    unittest.main()
