"""Charged cold-cache events and complete counts for unbalanced boundaries."""

from collections import Counter
import hashlib
import json
from pathlib import Path
import time

from arithmetic_return_family import inverse_sweep
from scalar_counter import streaming_count
from surplus_silence_counting import SurplusSilenceCounter, WorkLimit


def literal_event(state, threshold=1, cap=2000000):
    started = time.monotonic()
    state = tuple(state)
    for elapsed in range(1, cap+1):
        state = inverse_sweep(state)
        if state[-1] >= threshold:
            return {'clock': elapsed, 'endpoint': state,
                    'work': {'inverse_sweeps': elapsed, 'inverse_gates': elapsed*(len(state)-1)},
                    'elapsed_seconds': time.monotonic()-started}
    raise RuntimeError('literal reference capped; no first-event conclusion')


def check_ledger(solver, elapsed):
    work = solver.work
    assert work['literal_sweeps']+work['cache_reused_clock'] == elapsed
    assert sum(clock*hits for clock, hits in solver.cache_hit_clocks.items()) == work['cache_reused_clock']
    assert sum(solver.cache_hit_clocks.values()) == work['event_cache_hits']
    assert work['inverse_sweeps'] == work['literal_sweeps']+work['catalogue_sweeps']
    assert work['event_coordinates_retained'] == sum(2*len(state) for state, threshold in solver.events)


def audit(progress=None):
    source = Path(__file__).with_name('results')/'scalar-fibre-audit.json'
    raw = source.read_bytes()
    saved = json.loads(raw)['normalized_canonical_exceptions']['records']
    references, normalization = [], Counter()
    for r in saved:
        state = tuple(r['target'])
        for _ in range(r['trailing_ones']-1):
            state = inverse_sweep(state)
            normalization['inverse_sweeps'] += 1
            normalization['inverse_gates'] += len(state)-1
            assert state[-1] == 0
        assert state == tuple(r['collapsed_state'])
        literal = literal_event(state)
        assert literal['clock'] == r['remaining_reference_clock']
        assert literal['clock']+r['trailing_ones']-1 == r['reference_clock']
        references.append({'target': r['target'], 'normalized_input': state,
                           'normalization_steps': r['trailing_ones']-1,
                           'full_scalar_clock': r['reference_clock'], 'literal': literal})
    cases = []
    reuse_checks = {}

    def verify_reuse(record):
        if record is None:
            return
        key = tuple(record['input']), record['threshold']
        if key not in reuse_checks:
            checked = literal_event(key[0], key[1])
            assert checked['clock'] == record['clock'] and checked['endpoint'] == tuple(record['output'])
            reuse_checks[key] = {'event': record, 'independent_literal': checked}

    for job, blocks in ((0, (4, 8, 10, 12)), (1, (10,)), (2, (10,))):
        reference = references[job]
        for block in blocks:
            for units in (False, True):
                solver = SurplusSilenceCounter(block, allow_unit_boundary=units)
                started = time.monotonic()
                try:
                    elapsed, endpoint, hit = solver.event(reference['normalized_input'])
                    assert hit and elapsed == reference['literal']['clock']
                    assert endpoint == reference['literal']['endpoint']
                    check_ledger(solver, elapsed)
                    result = {'status': 'verified', 'clock': elapsed, 'endpoint': endpoint}
                except WorkLimit as error:
                    result = {'status': 'work_limit', 'reason': str(error)}
                result.update({'job': job, 'block_limit': block, 'mass_limit': block,
                               'allow_unit_boundary': units, **solver.statistics(),
                               'elapsed_seconds': time.monotonic()-started})
                verify_reuse(result['largest_reused_event'])
                if job == 0 and block == 12 and units and result['status'] == 'verified':
                    before = solver.work.copy()
                    actual = solver.event(reference['normalized_input'])
                    assert actual == (elapsed, endpoint, True)
                    result['warm_full_input_control'] = {'clock': elapsed,
                        'additional_work': dict(solver.work-before),
                        'scope': 'reuses the whole already-solved input; excluded from cold result'}
                cases.append(result)
                if progress:
                    progress(f'event job={job}, b={block}, unit-boundary={units}: {result["status"]}')

    small = []
    for n in range(1, 19):
        reference = streaming_count(n)
        for memo in (False, True):
            solver = SurplusSilenceCounter(4, memoize=memo)
            result = solver.count(n)
            assert result['status'] == 'verified'
            assert all(result[k] == reference[k] for k in ('period', 'epsilon', 'pulses'))
            check_ledger(solver, result['required_elapsed_clock'])
            small.append(result)
    large = []
    for n, blocks in ((16, (8,)), (28, (8,)), (35, (8, 12)), (50, (8, 12))):
        reference = streaming_count(n)
        variants = []
        for block in blocks:
            solver = SurplusSilenceCounter(block)
            result = solver.count(n)
            if result['status'] == 'verified':
                assert all(result[k] == reference[k] for k in ('period', 'epsilon', 'pulses'))
                check_ledger(solver, result['required_elapsed_clock'])
                verify_reuse(result['largest_reused_event'])
            variants.append(result)
            if progress:
                progress(f'full count n={n}, b={block}: {result["status"]}')
        large.append({'width': n, 'independent_forward_reference': reference, 'variants': variants})
    return {'source_sha256': hashlib.sha256(raw).hexdigest(),
            'normalization_work': dict(normalization), 'event_references': references,
            'cold_event_cases': cases, 'largest_reuse_checks': list(reuse_checks.values()),
            'small_complete_counts': small, 'larger_complete_counts': large,
            'clock_identity': 'literal leaf sweeps + reused cached clock = queried clock; cycle construction is additional',
            'limitations': ['all block limits are finite experiments; no asymptotic event-cache bound',
                            'timings are single runs on this environment, not a statistical benchmark',
                            'nested block_elapsed counters overlap and must not be added as clock savings',
                            'a warm full-input cache hit is not a cold constructor',
                            'fewer local gate evaluations need not imply lower total work or wall time']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(lambda line: print(line, flush=True)), indent=2)+'\n')
