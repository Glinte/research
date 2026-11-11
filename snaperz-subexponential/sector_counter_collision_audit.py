"""Exact finite controls for exponentially many counter collisions."""

from hashlib import sha256
import json
from pathlib import Path

from balanced_block_filter_audit import deterministic_sector_model
from binary_sweep_transducer import encode_catalan
from local_score_obstruction import sector
from sector_counter_collisions import (
    canonical_phase, common_features, construct_foreign, foreign_count,
    loop_certificate, verify_loop_certificate,
)
from sector_counter_obstruction import edge_counts
from snaperz import states, sweep
from template_synthesis import prefix_color


def main():
    model, _ = deterministic_sector_model()
    certificate = loop_certificate(model)
    verify_loop_certificate(certificate)
    rows, checked, digest = [], 0, sha256()
    for m in range(2, 9):
        paths = [encode_catalan(x) for x in states(m) if encode_catalan(x).startswith('11')]
        for remainder in (0, 2):
            n = 4*m+remainder
            canonical = canonical_phase(n)
            assert canonical == sweep(sweep((1,)*n))
            expected = common_features(certificate, n)
            assert edge_counts(model, canonical) == (expected['final_state'], expected['transition_counts'])
            assert prefix_color(canonical[:3]) == 0
            family = set()
            for path in paths:
                x = construct_foreign(n, path)
                assert x not in family
                family.add(x)
                assert sum(x) == n and all(sum(x[:k]) >= k for k in range(1, n+1))
                assert sector(x) == 0 and prefix_color(x[:3]) == prefix_color(sweep(x)[:3]) == 1
                assert edge_counts(model, x) == (expected['final_state'], expected['transition_counts'])
                assert x[-1] == expected['terminal_coordinate'] and x != (n,)+(0,)*(n-1)
                digest.update(bytes((n,))+bytes(x))
            bound = foreign_count(n)
            assert len(family) == bound['exact_count']
            checked += len(family)
            rows.append({'width': n, 'canonical_phase': canonical, 'foreign_count': len(family),
                         'example_foreign': construct_foreign(n, '1'*m+'0'*m),
                         'common_features': expected, 'bound': bound})
    large = []
    for n in (1000000, 10**50):
        features = common_features(certificate, n)
        assert sum(features['transition_counts']) == 2*n
        large.append({'width': str(n), 'bound': foreign_count(n, materialize=False),
                      'common_features': features, 'physical_words_expanded': 0})
    result = {'theorem': 'C_floor(n/4)-C_(floor(n/4)-1) certified foreign states share the complete '
                        'sector-DFA transition histogram of A_n^2 O_n at every even n>=8',
              'loop_certificate': certificate, 'literal_rows': rows,
              'distinct_foreign_states_checked': checked, 'foreign_stream_sha256': digest.hexdigest(),
              'canonical_phase_sweeps': 2*len(rows), 'complete_canonical_orbits_traversed': 0,
              'large_symbolic_controls': large,
              'limitations': ['known prefix color chi distinguishes this family',
                              'does not exclude symbolic counting and correction',
                              'counter feedback and ordered noncommuting updates remain outside']}
    directory = Path(__file__).parent
    names = ['sector_counter_collisions.py', 'sector_counter_collision_audit.py',
             'sector_counter_obstruction.py', 'balanced_block_filter_audit.py',
             'local_score_obstruction.py', 'template_synthesis.py', 'snaperz.py']
    result['source_sha256'] = {name: sha256((directory/name).read_bytes()).hexdigest() for name in names}
    target = directory/'results'/'sector-counter-collisions.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'saved': str(target), 'distinct_foreign_states_checked': checked,
                      'canonical_phase_sweeps': result['canonical_phase_sweeps'],
                      'widths': [row['width'] for row in rows],
                      'million_width_lower_bound_exponent': large[0]['bound']['power_of_two_lower_bound_exponent']}, indent=2))


if __name__ == '__main__':
    main()
