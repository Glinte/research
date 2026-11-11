"""Charged verification of the driven clock latch, not a faster constructor."""

from collections import Counter
import hashlib
import json
from pathlib import Path
import time

from arithmetic_return_family import inverse_sweep
from eroding_prefix import ErasureClassifier
from forced_clock_latch import (capture_until_latched, eventual_state,
                                forced_inverse_step, normal_form)
from snaperz import states, sweep


def audit(progress=None):
    classifier = ErasureClassifier()
    small, construction, validation = [], Counter(), Counter()
    for width in range(1, 10):
        core_counts, tails = Counter(), set()
        max_transient = 0
        for state in states(width):
            form = normal_form(state)
            core = form['core_width']
            assert core == classifier.classify(state)[0]
            core_counts[core] += 1
            max_transient = max(max_transient, form['transient'])
            for key, value in form['work'].items():
                if key.startswith('peak_'):
                    construction[key] = max(construction[key], value)
                else:
                    construction[key] += value
            cycle_cost = len(form['residual_cycle']) if core else 0
            assert form['work'].get('inverse_sweeps', 0) == form['transient']+cycle_cost
            current = state+(1,)
            horizon = form['transient']+2*len(form['residual_cycle'])+3
            for elapsed in range(horizon+1):
                if elapsed >= form['transient']:
                    assert current == eventual_state(form, elapsed)
                    validation['normal_form_state_comparisons'] += 1
                if elapsed < horizon:
                    current = forced_inverse_step(current)
                    validation['forced_sweeps'] += 1
                    validation['forced_gates'] += width
            if not core:
                tail = tuple(form['frozen_suffix'])
                assert tail not in tails
                tails.add(tail)
                decoded = ()
                for clock in (value-1 for value in tail):
                    decoded += (1,)
                    for _ in range(clock):
                        decoded = sweep(decoded)
                        validation['decode_forward_sweeps'] += 1
                        validation['decode_forward_gates'] += len(decoded)-1
                assert decoded == state
        small.append({'width': width, 'states': sum(core_counts.values()),
                      'core_counts': dict(core_counts),
                      'distinct_erodible_frozen_tails': len(tails),
                      'max_transient': max_transient})
    if progress:
        progress('complete Catalan normal forms through width nine verified')

    source = Path(__file__).with_name('results')/'scalar-fibre-audit.json'
    raw = source.read_bytes()
    saved = json.loads(raw)['normalized_canonical_exceptions']['records']
    jobs, normalization = [], Counter()
    for index, record in enumerate(saved):
        state = tuple(record['target'])
        for _ in range(record['trailing_ones']-1):
            state = inverse_sweep(state)
            normalization['inverse_sweeps'] += 1
            normalization['inverse_gates'] += len(state)-1
        assert state == tuple(record['collapsed_state'])
        started = time.monotonic()
        ordinary = state
        clock = 0
        while ordinary[-1] == 0:
            ordinary = inverse_sweep(ordinary)
            clock += 1
            if clock >= 2000000:
                raise RuntimeError('reference work limit')
        reference_seconds = time.monotonic()-started
        assert clock == record['remaining_reference_clock']
        started = time.monotonic()
        captured = capture_until_latched(state)
        capture_seconds = time.monotonic()-started
        assert captured['clock'] == clock
        assert captured['captured_value'] == 1+clock
        assert captured['work']['forced_sweeps'] == clock+1
        jobs.append({'index': index, 'normalized_input': state,
                     'reference_clock': clock,
                     'reference_work': {'inverse_sweeps': clock,
                                        'inverse_gates': clock*(len(state)-1)},
                     'reference_seconds': reference_seconds,
                     'capture': captured, 'capture_seconds': capture_seconds})
        if progress:
            progress(f'job {index}: clock {clock}, latch steps {clock+1}')

    # A bounded probe of the initially proposed long homogeneous timer.
    # The prefix is a root concatenation, so every target is erodible.
    timers = []
    timer_work = Counter()
    for parts in ((2, 2), (3, 2), (2, 3), (4, 2)):
        prefix = tuple(x for part in parts for x in (part,)+(0,)*(part-1))
        records = []
        for length in range(3, 21):
            current = prefix+(1,)*length
            clock = None
            for elapsed in range(1, 100001):
                current = inverse_sweep(current)
                timer_work['inverse_sweeps'] += 1
                timer_work['inverse_gates'] += len(current)-1
                if current[-1] == 1:
                    clock = elapsed
                    break
            records.append({'trailing_ones': length, 'clock': clock,
                            'status': 'verified' if clock is not None else 'work_limit',
                            'excess_over_2L': None if clock is None else clock-2*length})
        timers.append({'root_parts': parts, 'records': records})

    return {'small_normal_forms': small, 'normal_form_construction_work': dict(construction),
            'independent_validation_work': dict(validation),
            'forward_core_classification_work': classifier.statistics(),
            'source_sha256': hashlib.sha256(raw).hexdigest(),
            'normalization_work': dict(normalization), 'saved_clock_jobs': jobs,
            'homogeneous_timer_probe': timers, 'timer_probe_work': dict(timer_work),
            'limitations': ['eventual constants are constructed by explicit first-hit traversal',
                            'large jobs verify only the captured coordinate, not their full normal form',
                            'timer samples imply no all-length affine or non-affine classification',
                            'single-run timings are not statistical benchmarks',
                            'no new period, midpoint, or asymptotic counting bound']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    result = audit(lambda line: print(line, flush=True))
    Path(args.output).write_text(json.dumps(result, indent=2)+'\n')
