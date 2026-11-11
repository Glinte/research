"""Prefix-aware pair-charge obstruction and a deliberately paid phase fit.

The uniform proof is in pair-charge-clock-obstruction.md. The feature
learner enumerates its source orbit and is not a fast counting algorithm.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import lcm

from pair_marginal_obstruction import INTEGER_DELTA, canonical_cycle
from recurrent_rotor_counting import required_clock_part
from snaperz import sweep


NEW_TRADE = ((35, -1), (47, 1), (71, 1), (99, -1), (103, -1), (145, -1),
             (169, -1), (177, 1), (203, 1), (235, 1), (247, -1), (301, 1))
BASE_HORIZON = 435


def phase_trade():
    combined = Counter({t: 2*c for t, c in NEW_TRADE})
    for t, c in INTEGER_DELTA:
        combined[t] += 13*c
    return tuple(sorted((t, c) for t, c in combined.items() if c))


def augmented_cells(state):
    mass, result = 0, []
    for value in state:
        result.append((value, mass))
        mass += value
    return tuple(result)


def pair_cancellation(rows, trade):
    """Verify every augmented unary/pair indicator with exact integers.

    rows is indexed by the times occurring in trade; a list or dict works.
    This certificate check does not infer membership in any actual orbit.
    """
    augmented = {t: augmented_cells(rows[t]) for t, _ in trade}
    width = len(next(iter(augmented.values())))
    if any(len(row) != width for row in augmented.values()):
        raise ValueError('common state width required')
    insertions = checks = 0
    for degree in (1, 2):
        for scope in combinations(range(width), degree):
            counts = Counter()
            for t, coefficient in trade:
                counts[tuple(augmented[t][i] for i in scope)] += coefficient
                insertions += 1
            checks += 1
            if any(counts.values()):
                return {'cancels': False, 'failed_scope': scope,
                        'scope_checks': checks, 'histogram_insertions': insertions}
    return {'cancels': True, 'scope_checks': checks, 'histogram_insertions': insertions}


def block_pair_cancellation(history, trade, cuts):
    """Check the stronger whole-block trade and fixed masses used in proof."""
    boundaries = (0,)+tuple(cuts)+(len(history[0]),)
    rows = {t: tuple(history[t][a:b] for a, b in zip(boundaries, boundaries[1:]))
            for t, _ in trade}
    blocks = len(boundaries)-1
    masses = [sorted({sum(row[j]) for row in rows.values()}) for j in range(blocks)]
    assert all(len(values) == 1 for values in masses)
    for a, b in combinations(range(blocks), 2):
        counts = Counter()
        for t, coefficient in trade:
            counts[rows[t][a], rows[t][b]] += coefficient
        assert not any(counts.values())
    return {'lengths': [b-a for a, b in zip(boundaries, boundaries[1:])],
            'masses': [values[0] for values in masses],
            'distinct_values': [len({row[j] for row in rows.values()}) for j in range(blocks)],
            'pair_checks': blocks*(blocks-1)//2}


def family_parameters(width):
    if type(width) is not int or width < 16 or width % 16 > 2:
        raise ValueError('width must be 16q+r, q>=1, r in {0,1,2}')
    return divmod(width, 16)


def lifted_state(width, t, base_history):
    q, r = family_parameters(width)
    if not 0 <= t <= BASE_HORIZON or len(base_history) <= t:
        raise ValueError('time outside the certified block-lift horizon')
    tail = () if r == 0 else (1,) if r == 1 else (1, 1) if t % 2 == 0 else (2, 0)
    return base_history[t]*q+tail


def pair_clock_requirement(width, claimed_period, module_periods=()):
    """Necessary clock divisor only; no simulator or canonical count inferred."""
    family_parameters(width)
    if type(claimed_period) is not int or claimed_period < width+435:
        raise ValueError('claimed period violates the certified root-free interval')
    periods = tuple(module_periods)
    if any(type(m) is not int or m < 1 for m in periods):
        raise ValueError('positive integer clock periods required')
    required = required_clock_part(4, claimed_period)
    combined = lcm(*periods)
    return {'width': width, 'claimed_period': claimed_period, 'data_increment_order_divides': 4,
            'required_clock_divisor': required, 'combined_clock_period': combined,
            'passes_necessary_condition': combined % required == 0,
            'simulation_constructed': False, 'canonical_period_verified': False}


def evaluate_potential(terms, state):
    """Evaluate supplied rational indicator terms, including on other widths."""
    if any(i >= len(state) for key, _ in terms for i, _ in key):
        raise ValueError('state shorter than the supplied feature positions')
    return sum((value for key, value in terms if all(state[i] == a for i, a in key)),
               Fraction(0))


def fit_paid_phase(width=16, degree=3, max_sweeps=1000, max_features=10000,
                   max_elimination_updates=5000000):
    """Fit V(x_t)=t-p for t>0 and V(root)=0 on an explicitly paid orbit.

    Every feature is a product of at most degree positive-occupancy
    indicators. Zero indicators are in their linear span. Full row rank
    proves capacity to memorize arbitrary source labels, not generalization.
    Caps never produce a claimed fit or a canonical counting speedup.
    """
    if (type(degree) is not int or not 1 <= degree <= 3
            or type(max_features) is not int or max_features < 1
            or type(max_elimination_updates) is not int or max_elimination_updates < 0):
        raise ValueError('degree 1..3 and valid feature/operation caps required')
    orbit = canonical_cycle(width, cap=max_sweeps)
    period, lookup, basis = len(orbit), {}, {}
    updates = normalizations = source_features = 0

    def record(status, **extra):
        return {'status': status, 'width': width, 'degree': degree, 'source_period': period,
                'source_sweeps': period, 'source_gate_evaluations': period*(width-1),
                'source_coordinate_storage': period*width,
                'features': len(lookup), 'row_rank_so_far': len(basis),
                'source_active_feature_entries': source_features,
                'rational_elimination_updates': updates, 'rational_normalizations': normalizations,
                'fast_constructor': False, **extra}

    for t, state in enumerate(orbit):
        active = [(i, a) for i, a in enumerate(state) if a]
        keys = [()]+[key for d in range(1, degree+1) for key in combinations(active, d)]
        row = {}
        for key in keys:
            if key not in lookup:
                if len(lookup) >= max_features:
                    return record('inconclusive', reason='feature_cap', processed_states=t)
                lookup[key] = len(lookup)
            row[lookup[key]] = Fraction(1)
        source_features += len(keys)
        rhs = Fraction(t-period if t else 0)
        while row:
            pivot = min(row)
            if pivot not in basis:
                divisor = row[pivot]
                basis[pivot] = ({i: a/divisor for i, a in row.items()}, rhs/divisor)
                normalizations += len(row)+1
                break
            old, target = basis[pivot]
            if updates+len(old)+1 > max_elimination_updates:
                return record('inconclusive', reason='elimination_cap', processed_states=t)
            factor = row[pivot]
            rhs -= factor*target
            for i, a in old.items():
                value = row.get(i, 0)-factor*a
                if value:
                    row[i] = value
                else:
                    row.pop(i, None)
            updates += len(old)+1
        else:
            if rhs:
                return record('inconsistent_in_rational_feature_class', processed_states=t+1)

    weights, back_products = {}, 0
    for pivot, (row, rhs) in sorted(basis.items(), reverse=True):
        value = rhs-sum(a*weights.get(i, 0) for i, a in row.items() if i != pivot)
        back_products += len(row)-1
        if value:
            weights[pivot] = value
    terms = tuple((key, weights[index]) for key, index in lookup.items() if index in weights)
    values = [evaluate_potential(terms, state) for state in orbit]
    assert values == [Fraction(t-period if t else 0) for t in range(period)]
    assert all(period*int(t == 0)+values[(t+1) % period]-values[t] == 1
               for t in range(period))
    return record('fits_paid_source', processed_states=period, terms=terms,
                  backsubstitution_products=back_products,
                  literal_potential_evaluations=period, nonzero_terms=len(terms),
                  terms_by_arity=[sum(len(key) == d for key, _ in terms) for d in range(degree+1)],
                  arbitrary_source_label_interpolation=len(basis) == period,
                  maximum_coefficient_numerator_bits=max(abs(v.numerator).bit_length() for _, v in terms),
                  maximum_coefficient_denominator_bits=max(v.denominator.bit_length() for _, v in terms))


def transfer_until_failure(terms, width, max_sweeps=500):
    """Check unit increments from all ones, stopping before any root step."""
    family_parameters(width)
    state = (1,)*width
    before = evaluate_potential(terms, state)
    for t in range(max_sweeps):
        if state[0] == width:
            return {'status': 'root_reached', 'width': width, 'literal_sweeps': t}
        after_state = sweep(state)
        after = evaluate_potential(terms, after_state)
        if after-before != 1:
            return {'status': 'failed', 'width': width, 'first_failure_sweep': t+1,
                    'preceding_successful_increments': t, 'observed_increment': str(after-before),
                    'input_is_root': False, 'input_prefix': state[:18], 'output_prefix': after_state[:18],
                    'literal_sweeps': t+1, 'literal_gate_evaluations': (t+1)*(width-1),
                    'potential_evaluations': t+2}
        state, before = after_state, after
    return {'status': 'inconclusive', 'reason': 'transfer_sweep_cap', 'width': width,
            'literal_sweeps': max_sweeps, 'literal_gate_evaluations': max_sweeps*(width-1)}
