from collections import Counter
from itertools import product
import json
from pathlib import Path
import unittest

from arithmetic_return_family import Family, decode_canonical
from cubic_boolean_invariants import second_color
from eroding_prefix import ErasureClassifier
from first_deletion_obstruction import literal_event
from root_terminal_observation import (
    ObservationCatalogue, joint_color_audit, joint_color_domain,
    least_rotation, primitive_word, return_section_audit,
)
from snaperz import catalan_number, states, sweep
from template_synthesis import prefix_color
from terminal_observation import TerminalPartition, closed_cycle


class RootTerminalObservationTests(unittest.TestCase):
    def test_primitive_necklaces_against_every_small_binary_word(self):
        for n in range(1, 10):
            for symbols in product((0, 1), repeat=n):
                word = bytes(symbols)
                p = next(k for k in range(1, n+1) if n % k == 0 and word[:k]*(n//k) == word)
                self.assertEqual(primitive_word(word), word[:p])
                rotated, phase = least_rotation(word)
                self.assertEqual(rotated, min(word[k:]+word[:k] for k in range(n)))
                self.assertEqual(rotated, word[phase:]+word[:phase])

    def test_tower_generator_against_independent_color_filter(self):
        for n in range(4, 11):
            work = {'lower_states_constructed': 0, 'domain_constructor_sweeps': 0}
            supplied = list(joint_color_domain(n, work))
            actual = {bytes(x) for x in states(n) if prefix_color(x[:3]) == second_color(x) == 0}
            self.assertEqual(set(supplied), actual)
            self.assertEqual(len(supplied), len(actual))
            self.assertEqual(work['lower_states_constructed'], catalan_number(n-3))
            self.assertEqual(work['domain_constructor_sweeps'], len(actual)-2*catalan_number(n-3))

    def test_bottom_up_erasure_labels_and_necklaces_against_partition(self):
        rows = joint_color_audit(10)
        classifier = ErasureClassifier()
        for row in rows:
            n = row['width']
            erodible = [x for x in states(n) if prefix_color(x[:3]) == second_color(x) == 0
                        and classifier.classify(x)[0] == 0]
            partition = TerminalPartition(erodible)
            sizes = Counter(partition.labels[-1])
            self.assertEqual(row['erodible_physical_states'], len(erodible))
            self.assertEqual(row['infinite_history_classes'], partition.classes)
            self.assertEqual(row['ambiguous_history_classes'], sum(s > 1 for s in sizes.values()))
            self.assertEqual(row['maximum_history_class_size'], max(sizes.values()))

    def test_section_alignment_distinguishes_rotations_from_true_aliases(self):
        # Use the previously independently established 146/73 control.
        state = (1, 1, 2, 1, 1, 0, 1, 2, 1, 1, 1, 0)
        orbit = [bytes(x) for x in closed_cycle(state)]
        separate, shared = ObservationCatalogue(), ObservationCatalogue()
        separate.add(orbit, [(0, (1,)), (1, (2,))], contains_root=True)
        shared.add(orbit, [(0, (1,)), (73, (2,))], contains_root=True)
        self.assertEqual(separate.summary()['section_aliases'], 0)
        self.assertEqual(shared.summary()['section_aliases'], 1)
        self.assertEqual(shared.summary()['maximum_history_class_size'], 2)
        example = shared.summary()['examples']['aligned_section_states']
        self.assertNotEqual(example['first']['physical_state'], example['second']['physical_state'])

    def test_small_return_domains_replay_every_section_state(self):
        result = return_section_audit(4)
        expected = ((1, 467), (2, 935), (5, 2339), (13, 6084))
        for row, (section_states, physical_states) in zip(result['rows'], expected):
            self.assertEqual(row['physical_work']['physical_section_states_checked'], section_states)
            self.assertEqual(row['erodible_physical_states'], physical_states)
            self.assertEqual(row['section_history_classes'], section_states)
            self.assertFalse(row['canonical_cycle_has_a_terminal_alias'])

    def test_saved_witnesses_are_erodible_joint_color_cycles(self):
        result = json.loads(Path(__file__).with_name('results').joinpath('root-terminal-observation.json').read_text())
        classifier = ErasureClassifier()
        rows = result['joint_root_colors']+result['sixteen_zero_return']['rows']
        for row in rows:
            examples = row['examples']
            for kind in ('different_cycles', 'different_state_periods'):
                if kind not in examples:
                    continue
                example = examples[kind]
                cycles, endpoints, times = [], [], []
                for key in ('first', 'second'):
                    record = example[key]
                    seed, aligned = tuple(record['state']), tuple(record['aligned_state'])
                    orbit = closed_cycle(seed)
                    self.assertEqual(len(orbit), record['state_period'])
                    self.assertEqual(orbit[record['alignment_sweeps']], aligned)
                    cycle = closed_cycle(aligned)
                    cycles.append(set(cycle))
                    word = bytes(x[-1] for x in cycle)
                    self.assertEqual(''.join(map(str, primitive_word(word))), example['common_terminal_word'])
                    self.assertEqual(classifier.classify(aligned)[0], 0)
                    self.assertEqual(prefix_color(aligned[:3]), 0)
                    self.assertEqual(second_color(aligned), 0)
                    elapsed, endpoint = literal_event(aligned, len(cycle))
                    times.append(elapsed)
                    endpoints.append(endpoint[:-1])
                self.assertTrue(cycles[0].isdisjoint(cycles[1]))
                self.assertEqual(times[0], times[1])
                self.assertNotEqual(endpoints[0], endpoints[1])
            if 'hidden_state_phase' in examples:
                record = examples['hidden_state_phase']
                cycle = closed_cycle(tuple(record['aligned_state']))
                self.assertEqual(len(cycle), record['state_period'])
                self.assertEqual(cycle[record['terminal_period']], tuple(record['other_state']))
                self.assertNotEqual(cycle[0], cycle[record['terminal_period']])
                self.assertEqual(classifier.classify(cycle[0])[0], 0)
                self.assertEqual(prefix_color(cycle[0][:3]), second_color(cycle[0]))
                self.assertEqual(second_color(cycle[0]), 0)
                self.assertEqual(len(primitive_word(bytes(x[-1] for x in cycle))), record['terminal_period'])
        self.assertGreater(result['joint_root_colors'][10]['ambiguous_history_classes'], 0)
        self.assertIn('hidden_state_phase', result['sixteen_zero_return']['rows'][10]['examples'])
        self.assertTrue(all(row['section_aliases'] == 0 for row in result['sixteen_zero_return']['rows']))

    def test_domain_budgets_are_explicit(self):
        with self.assertRaises(ValueError):
            joint_color_audit(14, max_states=100)
        with self.assertRaises(ValueError):
            return_section_audit(8, max_states=100)
        with self.assertRaises(ValueError):
            primitive_word(b'')
        with self.assertRaises(ValueError):
            least_rotation(b'')

    def test_fixed_return_state_has_a_hidden_physical_half_period(self):
        reduced = (2, 3, 0, 1, 0, 1, 3, 0, 1, 0, 0)
        self.assertEqual(Family(31, 435).step(reduced), (reduced, 468))
        physical = decode_canonical(reduced, 16)
        orbit = closed_cycle(physical)
        self.assertEqual(len(orbit), 468)
        bits = bytes(x[-1] for x in orbit)
        self.assertEqual(primitive_word(bits), bytes([0]*86+[1, 1]+[0]*146))
        self.assertNotEqual(orbit[234], physical)
        self.assertEqual(ErasureClassifier().classify(physical), (0, 468))


if __name__ == '__main__':
    unittest.main()
