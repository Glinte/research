from collections import Counter
import unittest

from erasure_block_transforms import BLOCKS, TAIL_BLOCK, TAIL_PREFIX
from eroding_prefix import erase_step
from snaperz import sweep
from terminal_three_residual_audit import erase, orbit


class ResidualTests(unittest.TestCase):
    def test_exact_prefix_and_tail_clocks(self):
        work = Counter()
        prefix = erase(TAIL_PREFIX, 237197, work)
        self.assertEqual(prefix['status'], 'complete')
        self.assertEqual(prefix['elapsed'], 237197)
        self.assertEqual(prefix['deletions'][0], (227259, 35))
        self.assertEqual(prefix['deletions'][11], (227294, 24))
        self.assertEqual(erase(TAIL_BLOCK, 2555, work)['status'], 'complete')
        shorter = erase(TAIL_PREFIX, 237196, work)
        self.assertEqual(shorter['status'], 'sweep_cap')
        self.assertTrue(shorter['endpoint'])

    def test_independent_merges(self):
        prefix, joined = TAIL_PREFIX, TAIL_PREFIX + TAIL_BLOCK
        for _ in range(2555):
            prefix, joined = sweep(prefix), erase_step(joined)
        self.assertEqual(prefix, joined)
        a, b = TAIL_BLOCK * 2, TAIL_BLOCK * 3
        for _ in range(6324):
            a, b = erase_step(a), erase_step(b)
        self.assertEqual(a, b)
        self.assertEqual(len(a), 36)

    def test_canonical_exclusion_and_quiet_suffix(self):
        work = Counter()
        root = orbit((36,) + (0,) * 35, 40000, work)
        self.assertEqual(root['period'], 37586)
        control = erase(TAIL_PREFIX, root['period'], work)
        self.assertFalse(control['deletions'])
        self.assertEqual(len(control['endpoint']), 36)
        silent = orbit((2, 2, 0, 0), 3, work)
        self.assertEqual((silent['period'], silent['terminal_visits']), (3, 0))


if __name__ == '__main__':
    unittest.main()
