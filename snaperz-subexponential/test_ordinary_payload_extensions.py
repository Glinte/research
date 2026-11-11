from itertools import product
import unittest

from snaperz import sweep
from bounded_three import TAIL_CYCLES,shield_block
from ordinary_payload_extensions import maximum_word_profile,compatible_extensions,PersistentExtension,descendant_counts
from ordinary_payload_extensions_audit import audit_width,extension_controls,descendant_audit


class OrdinaryExtensionTests(unittest.TestCase):
    def test_all_short_binary_words(self):
        for length in range(1,14):
            for bits in product((0,1),repeat=length):
                if not any(bits):
                    continue
                original = maximum_word_profile(bits)
                word,steps = bits,0
                for _ in range(4):
                    following = maximum_word_profile(word)['next_word']
                    if following is None:
                        break
                    steps += 1
                    word = following
                self.assertEqual(steps,4 if original['persistent'] else original['active_steps'])
                if original['persistent']:
                    self.assertEqual(maximum_word_profile(maximum_word_profile(
                        maximum_word_profile(bits)['next_word'])['next_word'])['next_word'],bits)

    def test_independent_ordinary_graphs(self):
        for n in range(1,8):
            audit_width(n)

    def test_known_tails_and_period_doubling(self):
        singleton = compatible_extensions(((1,),))
        self.assertEqual(singleton['active'],(((2,0),(1,1)),))
        self.assertFalse(compatible_extensions(singleton['active'][0])['active'])
        orbit = TAIL_CYCLES[3]
        for width in (4,5):
            result = compatible_extensions(orbit)
            self.assertEqual(len(result['active']),1)
            orbit = result['active'][0]
            self.assertEqual(set(orbit),set(TAIL_CYCLES[width]))
        self.assertFalse(compatible_extensions(orbit)['active'])

    def test_symbolic_extension_and_large_controls(self):
        for count in range(15):
            for phase in range(3):
                base = shield_block(4,phase+1)
                actual = PersistentExtension(base,2,phase,count).materialize()
                self.assertEqual(actual,shield_block(4+count,phase+1))
        result = extension_controls()
        self.assertEqual(result['symbolic']['source_cycle_sweeps'],0)
        self.assertGreater(result['symbolic']['extensions'],10**100)

    def test_local_intertwining_with_active_terminal(self):
        # These are actual one-step height transitions, not an asserted
        # infinite terminal-110 orbit. Long terminal counts are conditional.
        examples = (((1,1,1),0),((2,0,1),1),((2,1,0),2))
        for state,phase in examples:
            for count in range(13):
                obj = PersistentExtension(state,2,phase,count)
                following = PersistentExtension(sweep(state),2,(phase+1)%3,count)
                self.assertEqual(sweep(obj.materialize()),following.materialize())
                for duration in range(13):
                    expected = sum((phase+t)%3 != (count-1)%3 for t in range(duration))
                    self.assertEqual(obj.terminal_visits(duration),expected)

    def test_descendant_generating_functions(self):
        result = descendant_audit(5)
        self.assertEqual(result['seeds'],12)
        self.assertEqual(descendant_counts(0,1,'constant',1)['doubled_period_cycles'],1)
        self.assertEqual(descendant_counts(2,6,'persistent',10**100)['total_cycles'],16)
        self.assertEqual(descendant_counts(1,5,2,5)['total_cycles'],0)

    def test_invalid_inputs_and_explicit_limits(self):
        for word in ((),(0,0),(True,1),(1,2)):
            with self.assertRaises(ValueError):
                maximum_word_profile(word)
        with self.assertRaises(ValueError):
            compatible_extensions(((2,0),))
        with self.assertRaises(ValueError):
            PersistentExtension((1,1,1),2,2,1)
        obj = PersistentExtension(shield_block(4,1),2,0,10**100)
        with self.assertRaises(ValueError):
            obj.materialize()
        with self.assertRaises(ValueError):
            obj.coordinate(obj.width)
        with self.assertRaises(ValueError):
            descendant_counts(1,5,'persistent',3)


if __name__ == '__main__':
    unittest.main()
