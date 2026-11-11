"""Replay the all-width sector-counter obstruction and literal controls."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from balanced_block_filter_audit import deterministic_sector_model
from cubic_boolean_invariants import second_color
from local_score_obstruction import sector
from sector_counter_obstruction import (
    compile_obstruction, edge_counts, reduce_vector, sweep_difference, verify_obstruction,
)
from snaperz import states, sweep
from uniform_dfa_invariants import compile_uniform_invariants, verify_uniform_certificate


def subtract(a, b):
    return [x-y for x, y in zip(a, b)]


def literal_controls(record):
    model, _ = deterministic_sector_model()
    rows, deviations = [], 0
    for n in (2, 4, 6, 8, 10, 12):
        references = {0: edge_counts(model, (1,)*n)[1], 1: edge_counts(model, (2, 0)*(n//2))[1]}
        counts = Counter()
        for x in states(n):
            phase = sector(x)
            if phase is None:
                continue
            after = sweep(x)
            assert sector(after) == 1-phase
            assert model.read(x) == (3 if phase == 0 else 14)
            if phase == 0:
                assert after[-1] == 0
            vector = subtract(edge_counts(model, x)[1], references[phase])
            assert not any(reduce_vector(vector, record['basis']))
            counts[phase] += 1
            deviations += 1
        rows.append({'width': n, 'aligned': counts[0], 'staggered': counts[1]})
    padding = root_marker_free = 0
    for row in record['sources']:
        x = tuple(row['physical'])
        for n in (8, 10, 16, 40):
            padded = x+(1,)*(n-len(x))
            assert sweep(padded) == sweep(x)+sweep((1,)*(n-len(x)))
            actual = subtract(sweep_difference(model, padded), sweep_difference(model, (1,)*n))
            assert actual == row['vector']
            padding += 1
            if n > 8:
                root = (n,)+(0,)*(n-1)
                assert root not in (padded, sweep(padded), (1,)*n, (2, 0)*(n//2))
                root_marker_free += 1
    for n in range(8, 42, 2):
        foreign = (1, 3, 0, 2, 0, 0)+(1,)*(n-6)
        assert sector(foreign) == 0 and second_color(foreign) == second_color(sweep(foreign)) == 1
        assert second_color((n,)+(0,)*(n-1)) == 0
    return {'by_width': rows, 'integer_deviations_checked': deviations,
            'physical_padded_edges': padding, 'root_marker_free_paddings': root_marker_free,
            'foreign_color_controls': 17,
            'canonical_orbit_sweeps': 0}


def large_padding_controls(record):
    model, _ = deterministic_sector_model()
    aligned = edge_counts(model, (1, 1), 3)
    staggered = edge_counts(model, (2, 0), 14)
    assert aligned[0] == 3 and staggered[0] == 14
    increment = subtract(aligned[1], staggered[1])
    base = sweep_difference(model, (1, 1))
    rows = []
    for n in (1000000, 10**50):
        for row in record['sources']:
            x = tuple(row['physical'])
            original = sweep_difference(model, x)
            padded = [v+(n-len(x))//2*d for v, d in zip(original, increment)]
            all_one = [v+(n-2)//2*d for v, d in zip(base, increment)]
            assert subtract(padded, all_one) == row['vector']
        rows.append({'width': str(n), 'verified_integer_identities': len(record['sources']),
                     'expanded_physical_states': 0, 'width_bit_length': n.bit_length()})
    return rows


def main():
    record = compile_obstruction()
    verification = verify_obstruction(record)
    model, _ = deterministic_sector_model()
    uniform = compile_uniform_invariants(model, 2, [0])
    verify_uniform_certificate(uniform)
    sector_edges = [row for row in uniform['sweep_edges'] if row['states'][0] in (3, 14)]
    assert {tuple(row['states']) for row in sector_edges} == {(3, 14), (14, 3)}
    result = {'theorem': 'every invariant additive transition counter on the sector DFA is constant '
                        'on the sector domain at each even width n>=8',
              'certificate': record, 'verification': verification,
              'sector_swap_certificate': uniform,
              'literal_controls': literal_controls(record),
              'large_padding_controls': large_padding_controls(record),
              'scope': ['weights and abelian group may depend on width',
                        'arbitrary initial and final-state additive offsets allowed',
                        'does not exclude nonlinear invariant decoders of changing counters',
                        'does not cover extra prefix-color or erasure-core features',
                        'no general subexponential pulse algorithm or impossibility theorem']}
    directory = Path(__file__).parent
    names = ['sector_counter_obstruction.py', 'sector_counter_audit.py', 'uniform_dfa_invariants.py',
             'balanced_block_filter_audit.py', 'local_score_obstruction.py', 'snaperz.py']
    result['source_sha256'] = {name: sha256((directory/name).read_bytes()).hexdigest() for name in names}
    target = directory/'results'/'sector-counter-obstruction.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'saved': str(target), 'verification': verification,
                      'literal_controls': result['literal_controls'],
                      'large_padding_controls': result['large_padding_controls']}, indent=2))


if __name__ == '__main__':
    main()
