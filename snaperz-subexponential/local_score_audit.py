"""Charged checks for the local-score obstruction and a global feature."""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path

from algebraic_membership import evaluate_word
from algebraic_membership_audit import record
from binary_sweep_transducer import encode_catalan
from cubic_boolean_invariants import second_color
from eroding_prefix import ErasureClassifier
from local_score_obstruction import (
    cube_error_floor, cube_label, cube_state, interaction_obstruction,
    minimum_allowed_order, projected_cube_score, sector, sector_score_model,
)
from pair_marginal_obstruction import canonical_cycle
from potential_counter import constant_model, unary_occupancy_family
from robust_root_isolation import compile_robust_certificate, solve_clock_family
from snaperz import states, sweep
from template_synthesis import prefix_color


def sector_controls(max_width=9):
    model = sector_score_model()
    rows = []
    for n in range(1, max_width+1):
        domain_count = accepted = 0
        for x in states(n):
            label = sector(x)
            assert evaluate_word(model, encode_catalan(x)) == int(label is not None)
            if label is not None:
                assert sector(sweep(x)) == 1-label
                accepted += 1
            domain_count += 1
        rows.append({'width': n, 'literal_states': domain_count, 'accepted_states': accepted,
                     'literal_sweeps': accepted, 'automaton_dimension': model.dimension})
    return rows


def cube_controls(widths=(6, 8, 10, 12, 14, 16, 20, 24)):
    erasure = ErasureClassifier(max_states=200000)
    rows = []
    for n in widths:
        orbit = set(canonical_cycle(n, cap=100000))
        checked = positives = 0
        for bits in product((0, 1), repeat=n//2-2):
            x = cube_state(n, bits)
            label = cube_label(bits)
            assert int(x in orbit) == label
            assert int(sector(x) is not None) == label
            assert prefix_color(x[:3]) == second_color(x) == 0
            if n <= 16:
                assert erasure.classify(x)[0] == 0
            checked += 1
            positives += label
        rows.append({'width': n, 'cube_states_checked': checked, 'canonical_cube_states': positives,
                     'comparison_orbit_sweeps': len(orbit),
                     'literal_erasure_checked': n <= 16,
                     'minimum_order_not_excluded': minimum_allowed_order(n)})
    return {'rows': rows, 'erasure_work': erasure.statistics()}


def projection_controls(max_dimension=8):
    rows = []
    for r in range(1, max_dimension+1):
        cube = tuple(product((0, 1), repeat=r))
        for degree in range(r+1):
            errors = [projected_cube_score(bits, degree)-cube_label(bits) for bits in cube]
            loss = sum(e*e for e in errors)
            assert loss == cube_error_floor(r, degree)
            # Independently check the normal equations against all retained
            # characters, including nonsymmetric ones.
            for mask in range(1 << r):
                if mask.bit_count() <= degree:
                    correlation = sum(e*(-1)**sum(b for j, b in enumerate(bits) if mask >> j & 1)
                                      for e, bits in zip(errors, cube))
                    assert correlation == 0
            rows.append({'dimension': r, 'degree': degree, 'squared_error': loss,
                         'literal_cube_values': len(cube)})
    return rows


def uniform_feature_controls():
    model = sector_score_model()
    rows = []
    for n in (2, 4, 6):
        result = solve_clock_family(n, model, unary_occupancy_family(n))
        if n <= 4:
            assert result['status'] == 'certified'
        else:
            assert result['canonical_counts'] is None
        rows.append({'width': n, 'feature_constructor_orbit_sweeps': 0,
                     'score_dimension': model.dimension, 'result': result})
    for n in (8, 16, 32, 64):
        result = compile_robust_certificate(n, model, constant_model(0))
        assert result['booleanity'] == result['invariance'] == 0
        rows.append({'width': n, 'feature_constructor_orbit_sweeps': 0,
                     'score_dimension': model.dimension, 'result': result})
    return rows


def audit():
    return {
        'theorem': 'Sublinear augmented-cell interaction order cannot meet the robust score certificate',
        'sector_controls': sector_controls(), 'cube_controls': cube_controls(),
        'orthogonal_projection_controls': projection_controls(),
        'uniform_global_feature_controls': uniform_feature_controls(),
        'large_width_bounds': [
            {**interaction_obstruction(n, n//4-1),
             'minimum_order_not_excluded': minimum_allowed_order(n)}
            for n in (16, 32, 64, 128, 256, 1024, 10000)],
        'scope': 'Arbitrary sums of functions of at most k (occupancy,prefix-mass) cells; any clock',
        'limitations': ['A global sector automaton escapes the additive-score obstruction',
                       'Foreign cycles remain in the sector; no uniform canonical construction',
                       'The lower-bound calculation uses no orbit; finite comparison audits explicitly do'],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    result = audit()
    args.output.write_text(json.dumps(record(result), indent=2)+'\n')
    print('Saved local-score audit:', args.output)
