from collections import Counter
from dataclasses import replace
import unittest

from erasure_block_transforms import (BLOCKS, PAIR_CLOCKS, TAIL_BLOCK, TAIL_PREFIX,
                                      TAIL_TIME, PairBoundary, TransformLimit,
                                      certify_pair, certify_tail, verify_pair, verify_tail)
from eroding_prefix import erase_step
from snaperz import states
from terminal_three_barrier import sharp_witnesses
from terminal_three_erasure import boundary_endpoint, paired_endpoint


def erase_power(source, time):
    for _ in range(time):
        source = erase_step(source)
    return source


class BlockTransformTests(unittest.TestCase):
    def test_three_pair_certificates(self):
        for i, clock in enumerate(PAIR_CLOCKS):
            certificate = certify_pair(BLOCKS[i])
            self.assertTrue(verify_pair(certificate))
            self.assertEqual(certificate.clock, clock)
            self.assertEqual(certificate.next_block, BLOCKS[i + 1])
            for copies in range(9):
                self.assertEqual(erase_power(BLOCKS[i] * copies, clock),
                                 BLOCKS[i + 1] * (copies // 2))
            with self.assertRaises(ValueError):
                verify_pair(replace(certificate, clock=clock + 1))

    def test_generic_small_pair_certificates(self):
        accepted = 0
        for n in range(1, 6):
            for block in states(n):
                try:
                    certificate = certify_pair(block, max_sweeps=100)
                except (PairBoundary, TransformLimit):
                    continue
                accepted += 1
                self.assertTrue(verify_pair(certificate))
                for copies in (3, 4, 5):
                    self.assertEqual(erase_power(block * copies, certificate.clock),
                                     certificate.next_block * (copies // 2))
        self.assertGreater(accepted, 5)

    def test_fourth_pair_fails_at_boundary(self):
        with self.assertRaises(PairBoundary) as raised:
            certify_pair(BLOCKS[-1])
        self.assertEqual(raised.exception.elapsed, 9803)
        self.assertEqual(raised.exception.pair[-1], 1)
        self.assertTrue(raised.exception.single)

    def test_prefix_tail_certificate_and_tampering(self):
        certificate = certify_tail(BLOCKS[-1], TAIL_TIME)
        self.assertTrue(verify_tail(certificate))
        self.assertEqual(certificate.prefix, TAIL_PREFIX)
        self.assertEqual(certificate.tail, TAIL_BLOCK)
        for copies in (1, 2, 3, 4):
            expected = () if copies == 1 else TAIL_PREFIX + TAIL_BLOCK * (copies - 2)
            self.assertEqual(erase_power(BLOCKS[-1] * copies, TAIL_TIME), expected)
        with self.assertRaises(ValueError):
            verify_tail(replace(certificate, tail=(1,)))
        bad = ('N' if certificate.loop_configuration[0] != 'N' else 'S',)
        with self.assertRaises(ValueError):
            verify_tail(replace(certificate, loop_configuration=bad + certificate.loop_configuration[1:]))

    def test_witness_checkpoints(self):
        for n, source in enumerate(sharp_witnesses(150), 1):
            for stages in range(4):
                elapsed, endpoint = paired_endpoint(n, stages)
                self.assertEqual(erase_power(source, elapsed), endpoint.materialize())
            if n in (47, 94, 95, 143, 150):
                elapsed, endpoint = boundary_endpoint(n)
                self.assertEqual(erase_power(source, elapsed), endpoint.materialize())
        elapsed, endpoint = boundary_endpoint(10**100 + 17)
        self.assertEqual(elapsed, 10**100 + 17 + 9988)
        self.assertEqual(endpoint.at(0), TAIL_PREFIX[0])
        self.assertEqual(endpoint.at(len(TAIL_PREFIX)), TAIL_BLOCK[0])
        with self.assertRaises(ValueError):
            endpoint.materialize()

    def test_caps_and_invalid_inputs(self):
        work = Counter()
        with self.assertRaises(TransformLimit):
            certify_pair((1, 2, 0), max_sweeps=2, work=work)
        self.assertEqual(work['pair_sweeps'], 2)
        with self.assertRaises(TransformLimit):
            certify_tail(BLOCKS[-1], TAIL_TIME, max_work=2)
        for block in ((), (0, 2), (2,), (True,)):
            with self.assertRaises(ValueError):
                certify_pair(block)
        with self.assertRaises(ValueError):
            paired_endpoint(100, 4)


if __name__ == '__main__':
    unittest.main()
