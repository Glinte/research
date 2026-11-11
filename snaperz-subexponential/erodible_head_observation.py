"""Finite exact head aliases on the erodible sixteen-zero return section.

Every complete physical cycle is replayed. This certifies failure of an
observation interface; it is not a counter or an asymptotic time bound.
"""

from hashlib import sha256
import json
from math import lcm
from pathlib import Path

from arithmetic_return_family import decode_canonical, work_ledger
from cubic_boolean_invariants import second_color
from eroding_prefix import ErasureClassifier
from root_terminal_observation import primitive_word
from scalar_counter import _advance
from template_synthesis import prefix_color


PAIRS = {
    'clock_and_period': ((2, 2, 0, 0), (2, 1, 0, 1)),
    'midpoint_with_period_supplied': ((1, 1, 1, 1), (1, 2, 1, 0)),
}


def _cycle(initial, limit=2000):
    state, orbit = list(initial), []
    for _ in range(limit):
        orbit.append(bytes(state))
        _advance(state)
        if tuple(state) == initial:
            assert len(set(orbit)) == len(orbit)
            return orbit
    raise ValueError('physical cycle exceeds the explicit replay budget')


def _on_section(state):
    return state[0] >= 17 and not any(state[1:17])


def certify():
    classifier, decoding, pairs = ErasureClassifier(), work_ledger(), {}
    sweeps = comparisons = 0
    for name, reduced_pair in PAIRS.items():
        cycles, records = [], []
        for reduced in reduced_pair:
            initial = decode_canonical(reduced, 16, decoding)
            orbit = _cycle(initial)
            period = len(orbit)
            sweeps += period
            core, horizon = classifier.classify(initial)
            assert core == prefix_color(initial[:3]) == second_color(initial) == 0
            assert _on_section(initial)
            first = next(t for t in range(1, period+1) if orbit[t % period][-1])
            records.append({
                'reduced_state': reduced, 'physical_state': initial,
                'core': core, 'chi': 0, 'eta': 0, 'erasure_horizon': horizon,
                'state_period': period,
                'head_period': len(primitive_word(bytes(s[0] for s in orbit))),
                'first_deletion_time': first,
                'first_deletion_endpoint': tuple(orbit[first % period][:-1]),
                'midpoint_bit': orbit[period//2][-1] if period % 2 == 0 else 0,
                'section_times': [t for t, s in enumerate(orbit) if _on_section(s)],
                'maximum_head': max(s[0] for s in orbit),
                'physical_cycle_sha256': sha256(b''.join(orbit)).hexdigest(),
            })
            cycles.append(orbit)
        span = lcm(*map(len, cycles))
        shared = len(cycles[0][0])
        for t in range(span):
            left, right = (orbit[t % len(orbit)] for orbit in cycles)
            shared = min(shared, next((i for i, (a, b) in enumerate(zip(left, right))
                                       if a != b), len(left)))
            assert _on_section(left) == _on_section(right)
        comparisons += span
        assert shared == 16
        assert records[0]['erasure_horizon'] == records[1]['erasure_horizon']
        assert records[0]['head_period'] == records[1]['head_period']
        prefix_word = tuple(s[:shared] for s in cycles[0])
        pairs[name] = {
            'states': records, 'common_future_prefix_cells': shared,
            'common_prefix_period': len(primitive_word(prefix_word)),
            'common_prefix_cycle_sha256': sha256(b''.join(primitive_word(prefix_word))).hexdigest(),
            'comparison_sweeps': span, 'entire_section_indicator_agrees': True,
        }
    return {
        'scope': 'exact information obstruction on erodible width-20 section inputs',
        'pairs': pairs,
        'work': {'physical_sweeps': sweeps, 'physical_gate_evaluations': 19*sweeps,
                 'phase_pair_comparisons': comparisons,
                 'decoding': decoding, 'erasure_classifier': classifier.statistics()},
        'limitations': [
            'neither pair lies on the width-20 canonical root cycle',
            'no growing-width hardness or erodible canonical-tail reduction is claimed',
            'full-state algorithms and richer learned representations are not excluded',
            'the root pulse formula is not asserted for these nonroot initial states',
        ],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(certify(), indent=2)+'\n')
