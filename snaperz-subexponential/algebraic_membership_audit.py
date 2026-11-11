"""Exact controls for the algebraic membership compiler, with paid baselines."""

from fractions import Fraction
import hashlib
import json
from pathlib import Path
from random import Random

from algebraic_membership import (
    Automaton, Poly, Work, color_family, compile_certificate, evaluate_word,
    generic_automaton, generic_pair, root_only_model, trie_model,
    compile_root_isolation, weighted_trie,
)
from binary_sweep_transducer import encode_catalan
from snaperz import catalan_number, states, sweep


VALUES = ('cardinality', 'terminal_one_count', 'booleanity', 'invariance',
          'root_equation', 'sweep_correlation', 'moments')


def direct_certificate(width, model):
    if not 1 <= width <= 8:
        raise ValueError('literal comparison is capped at width eight')
    sums = [0, 0, 0, 0]
    terminal = invariant = boolean = correlation = 0
    count = 0
    work = Work(20000000)
    for state in states(width):
        f = evaluate_word(model, encode_catalan(state), work)
        g = evaluate_word(model, encode_catalan(sweep(state)), work)
        for j in range(4):
            sums[j] += f**(j+1)
        terminal += f*state[-1]
        boolean += f*f*(f-1)*(f-1)
        invariant += (f-g)*(f-g)
        correlation += f*g
        count += 1
    return {'cardinality': sums[0], 'terminal_one_count': terminal,
            'booleanity': boolean, 'invariance': invariant,
            'root_equation': evaluate_word(model, '1'*width+'0'*width, work)-1,
            'sweep_correlation': correlation, 'moments': sums,
            'baseline_work': {'enumerated_states': count, 'literal_sweeps': count,
                              'literal_gates': count*(width-1), **work.record()}}


def record(value):
    if isinstance(value, Poly):
        return value.record()
    if isinstance(value, Fraction):
        return value.numerator if value.denominator == 1 else {'numerator': value.numerator, 'denominator': value.denominator}
    if isinstance(value, dict):
        return {key: record(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [record(item) for item in value]
    return value


def polynomial_summary(value):
    if isinstance(value, list):
        return [polynomial_summary(item) for item in value]
    if not isinstance(value, Poly):
        return record(value)
    return {'variables': value.variables, 'monomials': len(value.terms),
            'degree': max(map(sum, value.terms), default=0),
            'coefficient_sha256': hashlib.sha256(json.dumps(value.record(), sort_keys=True).encode()).hexdigest()}


def compare(width, model, compact=False):
    compiled = compile_certificate(width, model)
    direct = direct_certificate(width, model)
    for key in VALUES:
        assert compiled[key] == direct[key], (width, model.dimension, key)
    return {'width': width, 'dimension': model.dimension,
            'values': {key: polynomial_summary(compiled[key]) for key in VALUES} if compact else record({key: compiled[key] for key in VALUES}),
            'compiler_work': compiled['work'], 'baseline_work': direct['baseline_work']}


def color_solution(width):
    if width < 4:
        raise ValueError('the nonconstant color control starts at width four')
    theta = Poly.variable(1, 0)
    model = color_family(theta)
    compiled = compile_certificate(width, model)
    excluded = catalan_number(width)-catalan_number(width-1)-3*catalan_number(width-2)
    assert excluded > 0
    assert compiled['booleanity'] == excluded*theta**2*(theta-1)**2
    assert compiled['invariance'] == compiled['root_equation'] == 0
    scores = [compiled['cardinality'].evaluate([value]) for value in (0, 1)]
    assert scores[1] < scores[0]
    optimum = compiled['cardinality'].evaluate([1])
    terminal = compiled['terminal_one_count'].evaluate([1])
    assert optimum == catalan_number(width-1)+3*catalan_number(width-2)
    assert terminal == catalan_number(width-2)+3*catalan_number(width-3)
    return {'width': width, 'dimension': model.dimension,
            'constraints': record({key: compiled[key] for key in VALUES if key != 'moments'}),
            'real_feasible_parameters': [0, 1], 'minimum_parameter': 1,
            'minimum_cardinality': int(optimum), 'minimum_terminal_count': int(terminal),
            'solution_certificate': 'B=positive_constant*theta^2*(theta-1)^2; I=R=0; S is strictly decreasing in theta',
            'scope': 'Minimum in the supplied known-color family, not canonical counts',
            'compiler_work': compiled['work'], 'enumerated_states': 0, 'orbit_sweeps': 0}


def canonical_trie_control(width, extra_cycle=False):
    state = root = (width,)+(0,)*(width-1)
    orbit = []
    while True:
        orbit.append(state)
        state = sweep(state)
        if state == root:
            break
        assert len(orbit) < 10000
    members = set(orbit)
    paid_sweeps = len(orbit)
    if extra_cycle:
        assert width == 4
        state = other = (1, 2, 1, 0)
        while True:
            assert state not in members
            members.add(state)
            state = sweep(state)
            paid_sweeps += 1
            if state == other:
                break
    model = trie_model(encode_catalan(state) for state in sorted(members))
    compiled = compile_certificate(width, model)
    assert compiled['booleanity'] == compiled['invariance'] == compiled['root_equation'] == 0
    assert compiled['cardinality'] == len(members)
    assert compiled['terminal_one_count'] == sum(state[-1] for state in members)
    phase_values = {encode_catalan(state): (0 if phase == 0 else phase-len(orbit))
                    for phase, state in enumerate(orbit)}
    isolated = compile_root_isolation(width, model, weighted_trie(phase_values))
    assert isolated['canonical_certified'] == (not extra_cycle)
    assert isolated['root_isolation'] == (12 if extra_cycle else 0)
    return {'width': width, 'dimension': model.dimension, 'canonical_period': len(orbit),
            'accepted_states': len(members), 'extra_cycle': extra_cycle,
            'terminal_one_count': compiled['terminal_one_count'],
            'compiler_work': compiled['work'],
            'isolation_compiler_work': isolated['work'],
            'root_isolation_error': isolated['root_isolation'],
            'canonical_certified': isolated['canonical_certified'],
            'certified_counts': isolated.get('canonical_counts'),
            'constructor_work': {'literal_sweeps': paid_sweeps,
                                 'literal_gates': paid_sweeps*(width-1),
                                 'encoded_bits': len(members)*2*width},
            'root_isolation': 'Known from paid orbit construction' if not extra_cycle else 'False despite all three certification equations'}


def isolation_controls():
    records = []
    first = root_only_model()
    second = Automaton(([{0: 1, 1: -1}, {0: 2}], [{1: 1}, {0: -1, 1: 1}]),
                       {0: 1, 1: -1}, {0: Fraction(1, 2), 1: 1})
    zero = Automaton(([{0: 1}], [{0: 1}]), {0: 1}, {})
    for indicator, potential in ((first, second), (second, first), (first, zero)):
        for width in range(1, 6):
            compiled = compile_root_isolation(width, indicator, potential)
            size = compiled['cardinality']
            root = (width,)+(0,)*(width-1)
            direct, count = 0, 0
            for state in states(width):
                delta = (evaluate_word(potential, encode_catalan(sweep(state)))
                         -evaluate_word(potential, encode_catalan(state))
                         -evaluate_word(indicator, encode_catalan(state))+size*int(state == root))
                direct += delta*delta
                count += 1
            assert compiled['root_isolation'] == direct
            records.append({'width': width, 'indicator_dimension': indicator.dimension,
                            'potential_dimension': potential.dimension,
                            'root_isolation_error': record(direct),
                            'canonical_certified': compiled['canonical_certified'],
                            'compiler_work': compiled['work'], 'baseline_enumerated_states': count})
    symbolic = compile_root_isolation(2, *generic_pair(1, 1))
    assert symbolic['canonical_certified'] is None
    size = symbolic['cardinality']
    f = size*Fraction(1, 2)
    assert symbolic['root_isolation'] == 2*f*f
    return {'numeric_controls': records,
            'symbolic_one_state_pair': {'variables': 8, 'root_isolation': record(symbolic['root_isolation']),
                                        'compiler_work': symbolic['work']}}


def audit():
    rng = Random(20261109)
    signed = []
    for dimension in (1, 2, 3):
        for _ in range(3):
            def value():
                return Fraction(rng.randrange(-2, 3), 2)
            model = Automaton(tuple([{j: value() for j in range(dimension)}
                                     for _ in range(dimension)] for _ in range(2)),
                              {i: value() for i in range(dimension)},
                              {i: value() for i in range(dimension)})
            for width in range(1, 5):
                signed.append(compare(width, model))
    symbolic = [compare(3, generic_automaton(1), compact=True), compare(1, generic_automaton(2), compact=True),
                compare(4, color_family(Poly.variable(1, 0)))]
    full_two = compare(2, generic_automaton(2), compact=True)
    return {'theorem': 'Given a real weighted canonical indicator of dimension <=d, existential-real synthesis and both exact counts cost exp(O(d^2 log(n+d+1))) poly(n); the required representation bound remains unproved',
            'signed_rational_controls': signed,
            'symbolic_coefficient_comparisons': symbolic,
            'unrestricted_two_state_width_two': {'variables': 12, **full_two},
            'color_family_solutions': [color_solution(n) for n in (4, 12, 50, 100)],
            'root_only_controls': [{'width': n, **record(compile_certificate(n, root_only_model()))}
                                   for n in (1, 2, 8, 50)],
            'paid_canonical_controls': [canonical_trie_control(n) for n in (4, 5, 8)],
            'root_isolation_countercontrol': canonical_trie_control(4, extra_cycle=True),
            'root_isolation_equation_controls': isolation_controls(),
            'feasibility_solver': 'No general existential-real solver is implemented; the one-parameter color systems are solved exactly by their factored equations',
            'external_complexity_source': 'https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf, Theorem 2.16',
            'limitations': ['No small-dimensional canonical representation theorem is proved.',
                            'The compiler certifies an invariant root-containing set, not root isolation.',
                            'Numerically small errors are not exact certificates.',
                            'Finite state enumeration is used only by labeled comparison baselines.',
                            'The compiler charges weighted path updates; polynomial coefficient arithmetic is additional work.']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    Path(parser.parse_args().output).write_text(json.dumps(record(audit()), indent=2)+'\n')
