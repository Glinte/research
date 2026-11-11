"""Cold-cache counting controls and time-weighted scalar-clock coverage."""

import hashlib
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from inverse_silence_counting import InverseSilenceCounter, canonical_fibre_coverage
from scalar_counter import streaming_count


def link_saved_lazy_job(coverage):
    path = Path(__file__).with_name('results')/'deletion-job-scope.json'
    source = path.read_bytes()
    jobs = json.loads(source)['jobs']
    job = next(row for row in jobs if len(row['state']) == 50)
    target = next(row for row in coverage if row['width'] == 50)['largest_exceptions'][0]
    assert target['target'] == job['cycle']['first_deletion_endpoint']+[1]
    state, backward = tuple(job['state']), 0
    while backward < target['clock']:
        state = inverse_sweep(state)
        backward += 1
        if state[-1] == 1:
            break
    assert state[-1] == 1 and backward+job['saved_wait'] == target['clock']
    return {'source_artifact': path.name, 'source_sha256': hashlib.sha256(source).hexdigest(),
            'width': 50, 'saved_forward_wait': job['saved_wait'],
            'inverse_wait_to_preceding_section': backward,
            'full_endpoint_fibre_clock': target['clock'], 'endpoints_match': True,
            'work': {'inverse_sweeps': backward, 'inverse_gates': backward*49}}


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
        'existing_lazy_job_link': link_saved_lazy_job(coverage),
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
