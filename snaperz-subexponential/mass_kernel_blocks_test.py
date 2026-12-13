from unittest import TestCase

from mass_kernel_blocks import blocks
from mass_kernel_debit import DebitWall
from peak_gap_code import decode


class BlockTest(TestCase):
    def test_exact_census(self):
        for n in range(1, 32):
            table = DebitWall()
            table.count(n)
            expected = {x for x, k in table.choice.items() if k is None}
            observed = {block.digits for block in blocks(n)}
            self.assertEqual(observed, expected, n)

    def test_physical_states(self):
        for n in range(2, 20):
            for block in blocks(n):
                bits = (1,)+sum(((0,)*v+(1,) for v in block.digits), ())
                self.assertEqual(block.state, decode(bits)+(1,))
