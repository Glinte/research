"""Reproduce the queue obstructions with explicit literal-work ledgers."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from eroding_prefix import ErasureClassifier
from queue_arrival_obstruction import queue_run, second_tick_root_certificate
from snaperz import sweep
from static_orbit_counts import streaming_static_count


def audit():
    totals = Counter()

    def run(initial, arrivals=(), **options):
        result = queue_run(initial, arrivals, **options)
        totals['queue_runs'] += 1
        totals['queue_sweep_ticks'] += result['work']['sweep_ticks']
        totals['queue_local_gates'] += result['work']['local_gates']
        totals['cycle_states_retained_sum'] += result['work']['cycle_states_retained']
        return result

    horizon = [run((1,), limit=1), run((1,), (1,), limit=1)]
    assert [r['departure_count'] for r in horizon] == [1, 0]
    eventual = [run((2, 1, 0)), run((2, 1, 0), (1,), detect_cycle=True)]
    assert eventual[0]['departures'] == [1, 3, 4]
    assert eventual[1]['status'] == 'silent_cycle'
    assert eventual[1]['cycle_length'] == 3
    assert eventual[1]['departure_count'] == 0

    classifier = ErasureClassifier()
    certificates = []
    for width in range(3, 257):
        certificate = second_tick_root_certificate(width)
        root = (width,)+(0,)*(width-1)
        assert certificate['post_injection_state'] == (1,)+sweep(root)
        totals['root_prefix_check_sweeps'] += 1
        totals['root_prefix_check_gates'] += width-1
        totals['balanced_prefix_scan_coordinates'] += width+1
        # These larger certificates use the proved invariant, not a
        # finite no-deletion trace treated as evidence of nontermination.
        row = {key: value for key, value in certificate.items()
               if key not in ('post_injection_state', 'certificate_coordinate_reads')}
        if width <= 16:
            core, erasure_time = classifier.classify(certificate['post_injection_state'])
            assert core == width+1 and erasure_time is None
            row['independently_classified_core'] = core
        certificates.append(row)

    completion_rows = []
    for width in list(range(2, 37))+[50, 69]:
        root = (width,)+(0,)*(width-1)
        early, late, ones = run(root, (1,)), run(root, (width,)), run((1,)*width)
        assert all(r['status'] == 'complete' for r in (early, late, ones))
        assert early['elapsed_ticks'] == width+1+ones['elapsed_ticks']
        assert late['elapsed_ticks'] == width-1+ones['elapsed_ticks']
        assert early['departure_count'] == late['departure_count'] == width+1
        completion_rows.append({'width': width, 'arrival_at_one': early,
                                'arrival_at_width': late, 'unforced_ones': ones})

    parity = streaming_static_count(69, timeout=60)
    assert parity['status'] == 'verified'
    assert (parity['period'], parity['terminal_one_states'], parity['epsilon'],
            parity['pulses']) == (1125011, 791548, 0, 1124943)
    base = Path(__file__).parent
    names = ['queue_arrival_audit.py', 'queue_arrival_obstruction.py',
             'eroding_prefix.py', 'static_orbit_counts.py', 'scalar_counter.py',
             'snaperz.py', 'template_synthesis.py', 'sixteen_section.py']
    return {'status': 'verified', 'queue_tick_cap_per_run': 2000000,
            'finite_horizon_witness': horizon, 'eventual_count_witness': eventual,
            'whole_core_certificates': certificates,
            'independent_core_classification_work': classifier.statistics(),
            'terminating_completion_comparisons': completion_rows,
            'supplied_width_69_parity_control': parity,
            'work_totals': dict(totals),
            'accounting_scope': ('Queue ticks and local gates are counted separately from '
                                 'root-prefix checks, memoized core classification, and '
                                 'the parity control. Coordinate scan lengths are not '
                                 'a complete bit-operation or Python-overhead count.'),
            'source_sha256': {name: hashlib.sha256((base/name).read_bytes()).hexdigest()
                              for name in names},
            'asymptotic_claim': 'None from simulation; all-width statements use the proofs.'}


if __name__ == '__main__':
    result = audit()
    destination = Path(__file__).with_name('results')/'queue-arrival-obstruction.json'
    destination.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'output': str(destination), 'status': result['status'],
                      'comparisons': len(result['terminating_completion_comparisons']),
                      'core_certificates': len(result['whole_core_certificates']),
                      'work': result['work_totals'],
                      'core_work': result['independent_core_classification_work'],
                      'parity_control': result['supplied_width_69_parity_control']}, indent=2))
