"""Exact terminal-observation audit on the known root restrictions.

This is explicit finite cycle enumeration, not a fast counting method.
The joint-color tower generator and erasure classification have uniform
proofs. Observability claims are decided only on the audited domains.
"""

import json
from pathlib import Path

from arithmetic_return_family import decode_canonical, work_ledger
from canonical_tower_restriction import invariant_size
from eroding_prefix import ErasureClassifier
from return_cubic_invariants import return_table
from scalar_counter import _advance
from snaperz import catalan_number, states


def primitive_word(word):
    """KMP period of a supplied nonempty cyclic word."""
    if not word:
        raise ValueError('nonempty word required')
    borders = [0]*len(word)
    for i in range(1, len(word)):
        j = borders[i-1]
        while j and word[j] != word[i]:
            j = borders[j-1]
        if word[j] == word[i]:
            j += 1
        borders[i] = j
    period = len(word)-borders[-1]
    return word[:period] if len(word) % period == 0 else word


def least_rotation(word):
    """Linear scan; return the rotated word and its starting index."""
    if not word:
        raise ValueError('nonempty word required')
    doubled, n = word+word, len(word)
    i, j, matched = 0, 1, 0
    while i < n and j < n and matched < n:
        a, b = doubled[i+matched], doubled[j+matched]
        if a == b:
            matched += 1
            continue
        if a > b:
            i += matched+1
            i += i == j
        else:
            j += matched+1
            j += i == j
        matched = 0
    start = min(i, j)
    return doubled[start:start+n], start


class ObservationCatalogue:
    def __init__(self):
        self.groups, self.sections, self.examples = {}, {}, {}
        self.root_word = None
        self.cycles = self.states = self.word_bits = 0
        self.section_aliases = 0

    def add(self, orbit, sections=(), contains_root=False):
        word, phase = least_rotation(primitive_word(bytes(x[-1] for x in orbit)))
        self.cycles += 1
        self.states += len(orbit)
        self.word_bits += len(orbit)
        record = {'state': tuple(orbit[0]), 'alignment_sweeps': phase,
                  'aligned_state': tuple(orbit[phase]), 'state_period': len(orbit),
                  'terminal_period': len(word)}
        if contains_root:
            assert self.root_word is None
            self.root_word = word
        if len(orbit) > len(word):
            self.examples.setdefault('hidden_state_phase', {
                **record, 'other_state': tuple(orbit[(phase+len(word)) % len(orbit)]),
                'primitive_terminal_word': ''.join(map(str, word))})
        if word in self.groups:
            old = self.groups[word]
            pair = {'first': old['representative'], 'second': record,
                    'common_terminal_word': ''.join(map(str, word))}
            self.examples.setdefault('different_cycles', pair)
            if old['representative']['state_period'] != len(orbit):
                self.examples.setdefault('different_state_periods', pair)
            old['multiplicity'] += len(orbit)//len(word)
            old['cycles'] += 1
        else:
            self.groups[word] = {'representative': record,
                                 'multiplicity': len(orbit)//len(word), 'cycles': 1}
        for offset, reduced in sections:
            key = word, (offset-phase) % len(word)
            section_record = {'physical_state': tuple(orbit[offset]),
                              'reduced_state': tuple(reduced), 'state_period': len(orbit)}
            if key in self.sections:
                self.section_aliases += 1
                self.examples.setdefault('aligned_section_states', {
                    'first': self.sections[key], 'second': section_record,
                    'terminal_period': len(word)})
            else:
                self.sections[key] = section_record

    def summary(self):
        root = self.groups[self.root_word]
        return {'erodible_cycles': self.cycles, 'erodible_physical_states': self.states,
                'distinct_terminal_necklaces': len(self.groups),
                'infinite_history_classes': sum(map(len, self.groups)),
                'ambiguous_history_classes': sum(len(word) for word, group in self.groups.items()
                                                 if group['multiplicity'] > 1),
                'maximum_history_class_size': max(g['multiplicity'] for g in self.groups.values()),
                'section_history_classes': len(self.sections),
                'section_aliases': self.section_aliases,
                'canonical_cycle_has_a_terminal_alias': root['multiplicity'] > 1,
                'canonical_terminal_period': len(self.root_word),
                'examples': self.examples,
                'signature_work': {'input_word_bits': self.word_bits,
                                   'retained_primitive_word_bits': sum(map(len, self.groups)),
                                   'retained_cycle_representatives': len(self.groups),
                                   'retained_section_representatives': len(self.sections)}}


def joint_color_domain(width, work):
    """Two proved tower columns for each state of width n-3."""
    if not 4 <= width <= 255:
        raise ValueError('width from four through 255 required for byte states')
    for lower in states(width-3):
        work['lower_states_constructed'] += 1
        state = [lower[0]+3, 0, 0, 0]+list(lower[1:])
        for phase in range(lower[0]+3):
            yield bytes(state)
            if phase < lower[0]+2:
                _advance(state)
                work['domain_constructor_sweeps'] += 1
        state = [2, 0, lower[0]+1, 0]+list(lower[1:])
        yield bytes(state)
        _advance(state)
        work['domain_constructor_sweeps'] += 1
        yield bytes(state)


def joint_color_audit(max_width=15, max_states=2000000):
    if max_width < 4 or invariant_size(max_width) > max_states:
        raise ValueError('joint-color domain exceeds the explicit state budget')
    previous = {bytes(x) for x in states(3)}
    rows = []
    for width in range(4, max_width+1):
        work = {'lower_states_constructed': 0, 'domain_constructor_sweeps': 0,
                'cycle_sweeps': 0, 'terminal_prefix_membership_lookups': 0,
                'peak_live_orbit_states': 0, 'previous_erodible_states': len(previous)}
        domain = list(joint_color_domain(width, work))
        remaining = set(domain)
        assert len(remaining) == len(domain) == invariant_size(width)
        erodible, cycles, catalogue = set(), 0, ObservationCatalogue()
        root = bytes((width,)+(0,)*(width-1))
        for initial in domain:
            if initial not in remaining:
                continue
            state, orbit, labels = list(initial), [], set()
            while bytes(state) in remaining:
                key = bytes(state)
                remaining.remove(key)
                orbit.append(key)
                if key[-1]:
                    labels.add(key[:-1] in previous)
                    work['terminal_prefix_membership_lookups'] += 1
                _advance(state)
                work['cycle_sweeps'] += 1
            assert bytes(state) == initial and len(labels) <= 1
            cycles += 1
            work['peak_live_orbit_states'] = max(work['peak_live_orbit_states'], len(orbit))
            if labels == {True}:
                erodible.update(orbit)
                catalogue.add(orbit, contains_root=root in orbit)
        work['literal_gates'] = (width-1)*(work['cycle_sweeps']+work['domain_constructor_sweeps'])
        rows.append({'width': width, 'joint_color_states': len(domain),
                     'ordinary_cycles': cycles, 'work': work, **catalogue.summary()})
        previous = erodible
    return rows


def return_section_audit(max_residual_width=11, max_states=100000, max_erasure_states=10000000):
    if max_residual_width < 1 or catalan_number(max_residual_width) > max_states:
        raise ValueError('return domain exceeds the explicit state budget')
    classifier, rows = ErasureClassifier(max_erasure_states), []
    for m in range(1, max_residual_width+1):
        inputs, table, construction = return_table(m)
        visited, catalogue, decoding = set(), ObservationCatalogue(), work_ledger()
        work = {'physical_sweeps': 0, 'physical_gates': 0,
                'peak_live_orbit_states': 0, 'return_cycles': 0,
                'physical_section_states_checked': 0}
        root = (m,)+(0,)*(m-1)
        for i, seed in enumerate(inputs):
            if i in visited:
                continue
            j, elapsed, sections = i, 0, []
            while j not in visited:
                visited.add(j)
                sections.append((elapsed, inputs[j]))
                elapsed += inputs[j][0]+466
                j = table[j]
            assert j == i
            work['return_cycles'] += 1
            initial = decode_canonical(seed, 16, decoding)
            if classifier.classify(initial)[0]:
                continue
            state, orbit = list(initial), []
            for time in range(elapsed):
                orbit.append(bytes(state))
                _advance(state)
                if tuple(state) == initial:
                    assert time == elapsed-1
            assert tuple(state) == initial
            work['physical_sweeps'] += elapsed
            work['physical_gates'] += elapsed*(m+15)
            work['peak_live_orbit_states'] = max(work['peak_live_orbit_states'], len(orbit))
            for offset, reduced in sections:
                assert tuple(orbit[offset]) == decode_canonical(reduced, 16, decoding)
                work['physical_section_states_checked'] += 1
            catalogue.add(orbit, sections, any(reduced == root for _, reduced in sections))
        rows.append({'residual_width': m, 'physical_width': m+16, 'return_states': len(inputs),
                     'return_table_work': construction, 'physical_work': work,
                     'decoding_work': decoding, **catalogue.summary()})
    return {'rows': rows, 'erasure_classifier_work': classifier.statistics()}


def audit(max_joint=15, max_return=11):
    return {'scope': 'finite exact observation quotients on erodible root-color and sixteen-zero return domains',
            'joint_root_colors': joint_color_audit(max_joint),
            'sixteen_zero_return': return_section_audit(max_return),
            'limitations': ['these invariant supersets do not characterize the canonical cycle',
                            'rotated cycle aliases and aliases at simultaneously aligned section states are reported separately',
                            'full domain and physical cycle enumeration are charged; this is not a faster counter',
                            'no all-width canonical observability or period theorem follows']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    parser.add_argument('--max-joint', type=int, default=15)
    parser.add_argument('--max-return', type=int, default=11)
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(args.max_joint, args.max_return), indent=2)+'\n')
