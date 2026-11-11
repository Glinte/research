"""Potential-only certificates, independent physical checks, and synthesis."""

from fractions import Fraction
import json
from pathlib import Path
from random import Random

from algebraic_membership import (
    Automaton, Poly, evaluate_word, generic_automaton, root_only_model,
    weighted_trie,
)
from algebraic_membership_audit import polynomial_summary, record
from binary_sweep_transducer import encode_catalan
from potential_counter import (
    affine_span, compile_potential, pair_occupancy_family, solve_linear_family,
    unary_occupancy_family,
)
from snaperz import states, sweep, reference_count


CHECK_KEYS = ('loss', 'period_readout', 'terminal_readout', 'second_moment',
              'first_correlation', 'second_correlation', 'boundary_difference')


def direct_potential(width, model):
    if not 1 <= width <= 8:
        raise ValueError('independent enumeration is capped at width eight')
    domain = list(states(width))
    values = {state: evaluate_word(model, encode_catalan(state)) for state in domain}
    images = {state: sweep(state) for state in domain}
    root = (width,)+(0,)*(width-1)
    period = 1+values[root]-values[images[root]]
    g = {state: values[images[state]]-values[state]+period*int(state == root) for state in domain}
    before = next(state for state in domain if images[state] == root)
    boundary = values[before]-3*values[root]+3*values[images[root]]-values[images[images[root]]]
    return {'loss': sum((g[images[state]]-g[state])**2 for state in domain),
            'period_readout': period,
            'terminal_readout': sum(state[-1]*g[state] for state in domain),
            'second_moment': sum(value*value for value in values.values()),
            'first_correlation': sum(values[state]*values[images[state]] for state in domain),
            'second_correlation': sum(values[state]*values[images[images[state]]] for state in domain),
            'boundary_difference': boundary,
            'baseline_work': {'enumerated_states': len(domain),
                              'literal_sweeps': len(domain),
                              'literal_gates': len(domain)*(width-1)}}


def compare(width, model, compact=False):
    compiled = compile_potential(width, model)
    direct = direct_potential(width, model)
    for key in CHECK_KEYS:
        assert compiled[key] == direct[key], (width, model.dimension, key)
    return {'width': width, 'dimension': model.dimension,
            'values': {key: polynomial_summary(compiled[key]) if compact else record(compiled[key])
                       for key in CHECK_KEYS},
            'compiler_work': compiled['work'], 'baseline_work': direct['baseline_work']}


def paid_phase_control(width):
    root = state = (width,)+(0,)*(width-1)
    orbit = []
    while True:
        orbit.append(state)
        state = sweep(state)
        if state == root:
            break
        assert len(orbit) < 10000
    p = len(orbit)
    values = {encode_catalan(state): (0 if i == 0 else i-p) for i, state in enumerate(orbit)}
    model = weighted_trie(values)
    compiled = compile_potential(width, model)
    assert compiled['canonical_certified']
    assert compiled['canonical_counts']['period'] == p
    assert compiled['canonical_counts']['terminal_one_visits'] == sum(state[-1] for state in orbit)
    return {'width': width, 'dimension': model.dimension,
            'canonical_counts': compiled['canonical_counts'],
            'compiler_work': compiled['work'],
            'constructor_work': {'orbit_sweeps': p, 'orbit_gates': p*(width-1),
                                 'encoded_bits': 2*width*p}}


def synthesis_control(width, kind):
    builders = {'root': lambda n: affine_span([root_only_model()]),
                'unary': unary_occupancy_family, 'pair': pair_occupancy_family}
    model = builders[kind](width)
    result = solve_linear_family(width, model)
    # Reference comparison is performed after synthesis. It supplies no
    # target values, constraints, parameters, or labels to the solver.
    reference = reference_count(width)
    if result['status'] == 'certified':
        for key, value in reference.items():
            assert result['canonical_counts'][key] == value
    return {'family': kind, **record(result),
            'constructor_orbit_sweeps': 0,
            'reference_only_work': {'orbit_sweeps': reference['period'],
                                    'orbit_gates': reference['period']*(width-1)}}


def audit():
    rng = Random(20261110)
    numeric = []
    for dimension in (1, 2, 3):
        for _ in range(3):
            def value():
                return Fraction(rng.randrange(-2, 3), 2)
            model = Automaton(tuple([{j: value() for j in range(dimension)}
                                     for _ in range(dimension)] for _ in range(2)),
                              {i: value() for i in range(dimension)},
                              {i: value() for i in range(dimension)})
            for width in range(1, 6):
                numeric.append(compare(width, model))
    symbolic = [compare(4, generic_automaton(1), compact=True),
                compare(2, generic_automaton(2), compact=True),
                compare(3, generic_automaton(2), compact=True)]
    scalar_controls = []
    for n in (1, 2, 4, 50):
        row = compile_potential(n, generic_automaton(1))
        assert row['loss'] == (0 if n == 1 else 2)
        assert row['period_readout'] == 1
        scalar_controls.append({'width': n, 'loss': record(row['loss']), 'compiler_work': row['work']})
    return {
        'theorem': 'A single exact potential invariance loss certifies the canonical period and terminal count; linear feature families are solved globally by rational normal equations',
        'signed_rational_controls': numeric,
        'symbolic_coefficient_controls': symbolic,
        'one_state_identity_controls': scalar_controls,
        'exact_synthesis_controls': ([synthesis_control(n, 'root') for n in (1, 2, 3, 8)]
                                    +[synthesis_control(n, 'unary') for n in range(1, 6)]
                                    +[synthesis_control(n, 'pair') for n in (3, 4, 5)]),
        'paid_phase_controls': [paid_phase_control(n) for n in (1, 4, 8, 12)],
        'work_scope': 'Weighted path updates and the three root-neighbor gate computations are charged; polynomial coefficient arithmetic is additional. Synthesis controls use no orbit labels; separately charged reference laps only check completed outputs.',
        'limitations': [
            'No uniformly cheap all-width feature family spanning a clock potential is proved.',
            'The pair family is already excluded as an all-width route by the earlier augmented-pair theorem.',
            'General nonlinear real feasibility is not implemented.',
            'A positive minimum excludes the supplied family only.',
            'Nonzero small loss or its unverified readouts are not counting certificates.',
        ],
    }


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(record(audit()), indent=2)+'\n')
