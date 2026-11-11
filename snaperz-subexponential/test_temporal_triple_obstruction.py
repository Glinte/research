from itertools import product
import unittest

from pair_marginal_obstruction import initial_history
from snaperz import sweep
from temporal_triple_obstruction import (
    HORIZON, PERIOD, certificate, erodible_pair_certificate, phase_word,
)


class TemporalTripleObstructionTests(unittest.TestCase):
    def test_erodible_pair_cycle_is_noncanonical_and_never_rejected(self):
        proof = erodible_pair_certificate()
        self.assertEqual(proof['canonical_period'], 198)
        self.assertEqual(proof['foreign_period'], 32)
        self.assertEqual(proof['erasure_time'], 52)
        self.assertEqual(len(proof['adjacent_pair_match_phases']), 32)

    def test_complete_base_certificate_and_every_two_block_phase_pair(self):
        proof = certificate()
        cycle = proof['quiet_cycle']
        canonical = initial_history(32, HORIZON)
        tables = [{x[i:i+3] for x in canonical} for i in range(30)]
        words = set()
        for phases in product(range(PERIOD), repeat=2):
            x = phase_word(phases, cycle)
            self.assertTrue(all(x[i:i+3] in table for i, table in enumerate(tables)))
            self.assertEqual(sweep(x), phase_word(((t+1) % PERIOD for t in phases), cycle))
            words.add(x)
        self.assertEqual(len(words), PERIOD**2)

    def test_independent_multiblock_phases_follow_the_actual_sweep(self):
        proof = certificate()
        cycle = proof['quiet_cycle']
        for blocks in (1, 3, 5, 17, 65):
            phases = tuple((7*i*i+3*i) % PERIOD for i in range(blocks))
            x = phase_word(phases, cycle)
            for _ in range(PERIOD):
                self.assertEqual(x[-2:], (0, 0))
                x = sweep(x)
                phases = tuple((t+1) % PERIOD for t in phases)
                self.assertEqual(x, phase_word(phases, cycle))


if __name__ == '__main__':
    unittest.main()
