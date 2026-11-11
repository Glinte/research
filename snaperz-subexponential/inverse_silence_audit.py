"""Cold-cache counting controls and time-weighted scalar-clock coverage."""

import json
from pathlib import Path

from inverse_silence_counting import InverseSilenceCounter, canonical_fibre_coverage
from scalar_counter import streaming_count


def audit():
    small = []
    for width in range(1, 14):
        reference = streaming_count(width)
        for memoize in (False, True):
            result = InverseSilenceCounter(4, memoize).count(width)
            assert result['status'] == 'verified'
            assert all(result[key] == reference[key] for key in ('period', 'epsilon', 'pulses'))
            small.append(result)
    large, coverage = [], []
    for width in (16, 20, 28, 35, 40, 50):
        reference = streaming_count(width)
        variants = []
        for block in (2, 4, 6, 8, 10):
            result = InverseSilenceCounter(block).count(width)
            assert result['status'] == 'verified'
            assert all(result[key] == reference[key] for key in ('period', 'epsilon', 'pulses'))
            variants.append(result)
        large.append({'width': width, 'scalar_reference': reference, 'variants': variants})
        covered = canonical_fibre_coverage(width)
        assert covered['status'] == 'complete' and covered['period'] == reference['period']
        coverage.append(covered)
    return {
        'clock_conservation': 'literal_sweeps + cache_reused_clock = period + midpoint_replay; catalogue construction is extra',
        'small_controls': small,
        'larger_controls': large,
        'scalar_fibre_coverage': coverage,
        'limitations': [
            'without memoization this recursion performs exactly one literal inverse sweep per elapsed unit, at varying widths',
            'memoization is the only elapsed-time saving in this implementation; all stored states and reused clocks are charged',
            'small suffix cycles can be polynomial-size at logarithmic block limits, but no subexponential bound on recursive work or event-cache size is proved',
            'the scalar rule is sufficient only; inconclusive is not a proof of a larger clock',
            'high query accuracy does not imply coverage of the expensive waits',
        ],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2)+'\n')
