from itertools import product
import unittest

from scalar_counter import _advance
from oscillator_chain_returns import MACROS, decode, encode, local_return, phase_prefix
from oscillator_chain_audit import complete_level, local_certificates


class OscillatorChainTests(unittest.TestCase):
    def test_fixed_local_certificates(self):
        proof = local_certificates()
        self.assertEqual([len(c['trajectory']) for c in proof['certificates']],[24,298])

    def test_arbitrary_suffix_factorization(self):
        for macro in MACROS:
            for tail in ((),(0,),(1,),(7,0,2),(0,3,1,2,0)):
                full = list(phase_prefix(macro['phases'])+tail)
                right = list(tail)
                visits = 0
                for _ in range(macro['clock']):
                    visits += int(full[-1] == 1)
                    _advance(full)
                    _advance(right)
                self.assertEqual(tuple(full),phase_prefix(macro['next_phases'])+tuple(right))
                if not tail:
                    self.assertEqual(visits,0)

    def test_long_chain_endpoints_and_first_returns(self):
        for bits in ((0,),(1,0),(0,)+(1,0)*25,(1,0)+(0,1)*25):
            result = local_return(bits)
            state = list(encode(bits))
            for t in range(result['elapsed']):
                self.assertEqual(state[-1],0)
                _advance(state)
                if t+1 < result['elapsed']:
                    self.assertIsNone(decode(state))
            self.assertEqual(tuple(state),encode(result['endpoint']))
            self.assertEqual(result['literal_sweeps'],0)

    def test_small_complete_phase_maps(self):
        parent = None
        for blocks in range(1,4):
            level,mapping = complete_level(blocks,2000)
            self.assertEqual(set(mapping),set(product((0,1),repeat=blocks-1)))
            if parent is not None:
                self.assertTrue(all(e['target'][:-1] == parent[b[:-1]]['target'] for b,e in mapping.items()))
            parent = mapping

    def test_unsupported_and_nonbinary_codes(self):
        self.assertIsNone(local_return(()))
        self.assertIsNone(local_return((1,)))
        self.assertIsNone(local_return((1,1,0)))
        with self.assertRaises(ValueError):
            encode((0,2))
        state = phase_prefix((0,1))+(0,)
        self.assertEqual(decode(state)[1],(1,))


if __name__ == '__main__':
    unittest.main()
