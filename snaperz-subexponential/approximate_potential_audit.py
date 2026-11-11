"""Independent cycle-energy checks and explicitly paid model controls."""

from fractions import Fraction
import json
from pathlib import Path
from random import Random

from algebraic_membership import evaluate_word, weighted_trie
from algebraic_membership_audit import record
from approximate_potential import (
    compile_rounded_potential, cycle_constant, pair_loss_floor,
    rounding_certificate, solve_rounded_family,
)
from binary_sweep_transducer import encode_catalan
from pair_charge_clock import augmented_cells, pair_cancellation, phase_trade
from pair_marginal_obstruction import canonical_cycle
from potential_counter import affine_span, constant_model
from snaperz import catalan_number, states, sweep


def direct_cycle_readouts(lengths, values, observable):
    """Literal permutation cycles; no transfer compiler or cycle inequality."""
    size = sum(lengths)
    assert all(length > 0 for length in lengths)
    assert len(values) == len(observable) == size
    image, offset = [], 0
    for length in lengths:
        image.extend(offset+(j+1) % length for j in range(length))
        offset += length
    period = 1+values[0]-values[image[0]]
    g = [values[image[i]]-values[i]+period*int(i == 0) for i in range(size)]
    loss = sum((g[image[i]]-g[i])**2 for i in range(size))
    visits = sum(a*b for a, b in zip(g, observable))
    assert g[0] == 1 and sum(g) == period
    return {'loss': loss, 'period': period, 'visits': visits,
            'true_period': lengths[0], 'true_visits': sum(observable[:lengths[0]]),
            'maximum_squared_membership_error': max(
                (value-int(i < lengths[0]))**2 for i, value in enumerate(g)),
            'threshold_membership_correct': all(
                (value > Fraction(1, 2)) == (i < lengths[0]) for i, value in enumerate(g))}


def cycle_checks(samples=200):
    rng = Random(20261108)
    certified = foreign_cycle_cases = states_checked = 0
    for sample in range(samples):
        size = rng.randrange(1, 51)
        lengths, remaining = [], size
        while remaining:
            length = rng.randrange(1, remaining+1)
            lengths.append(length)
            remaining -= length
        foreign_cycle_cases += len(lengths) > 1
        observable = [rng.randrange(2) for _ in range(size)]
        if sample % 2:
            values = [Fraction(rng.randrange(-5, 6), rng.randrange(1, 8))
                      for _ in range(size)]
        else:
            p = lengths[0]
            values = [0]+[i-p for i in range(1, p)]
            for length in lengths[1:]:
                values.extend([rng.randrange(-5, 6)]*length)
            delta = Fraction(1, 16*size*size)
            values = [value+delta*rng.randrange(-1, 2) for value in values]
        row = direct_cycle_readouts(lengths, values, observable)
        assert (row['period']-row['true_period'])**2 <= cycle_constant(lengths[0])*row['loss']
        assert (row['visits']-row['true_visits'])**2 <= cycle_constant(size)*row['loss']
        assert row['maximum_squared_membership_error'] <= Fraction(size, 4)*row['loss']
        cert = rounding_certificate(size, row['loss'],
                                    {'period': row['period'], 'visits': row['visits']})
        for name in ('period', 'visits'):
            if cert['readouts'][name]['certified']:
                assert cert['readouts'][name]['candidate'] == row['true_'+name]
        if cert['membership_certified']:
            assert row['threshold_membership_correct']
        certified += cert['all_certified']
        states_checked += size
    return {'cases': samples, 'mixed_cycle_cases': foreign_cycle_cases,
            'certified_cases': certified, 'literal_states': states_checked,
            'seed': 20261108}


def sharpness_control(period, delta):
    delta = Fraction(delta)
    values = [Fraction(0)]
    g_prefix = Fraction(0)
    for t in range(1, period):
        j = t-1
        g_prefix += 1+Fraction(6*j*(period-j), period*(period*period-1))*delta
        values.append(g_prefix-period-delta)
    direct = direct_cycle_readouts([period], values, [1]*period)
    expected = Fraction(12, period*(period*period-1))*delta*delta
    assert direct['loss'] == expected
    assert direct['period']-period == delta
    assert cycle_constant(period)*expected == delta*delta
    cert = rounding_certificate(period, direct['loss'], {'period': direct['period']})
    if abs(delta) >= Fraction(1, 2):
        assert not cert['all_certified']
    return {'period': period, 'delta': delta, 'loss': direct['loss'],
            'squared_error_bound': cert['squared_error_bound'],
            'readout': direct['period'], 'certified': cert['all_certified'],
            'constructor_supplied_period': True, 'explicit_phase_values': period}


def paid_approximate_model(width):
    orbit = canonical_cycle(width, cap=10000)
    period = len(orbit)
    size = catalan_number(width)
    delta = Fraction(1, 8*size*size)
    values = {encode_catalan(state): (1+delta)*(0 if i == 0 else i-period)
              for i, state in enumerate(orbit)}
    model = weighted_trie(values)
    return model, orbit, delta


def paid_model_control(width, synthesize=False):
    model, orbit, delta = paid_approximate_model(width)
    period, visits = len(orbit), sum(x[-1] for x in orbit)
    if synthesize:
        # The constant gauge cannot remove the positive loss of the offset.
        result = solve_rounded_family(width, affine_span([constant_model()], offset=model))
        minimum = result['exact_synthesis']['minimum_loss']
        work = {key: value for key, value in result['exact_synthesis'].items()
                if key.endswith('_work')}
        if width >= 2:
            assert result['status'] == 'certified_by_rounding'
            assert result['exact_synthesis']['status'] == 'infeasible_in_family'
    else:
        result = compile_rounded_potential(width, model)
        minimum = result['potential']['loss']
        work = result['potential']['work']
        assert result['potential']['canonical_certified'] == (width == 1)
    assert minimum == (2*delta*delta if width >= 2 else 0)
    assert result['counts_certified']
    counts = result['canonical_counts']
    assert counts['period'] == period and counts['terminal_one_visits'] == visits
    epsilon = visits % 2 if width >= 2 else 0
    assert counts['pulses'] == (1+epsilon)*period-width+1
    dimension = result['exact_synthesis']['dimension'] if synthesize else model.dimension
    return {'width': width, 'dimension': dimension, 'synthesized_gauge': synthesize,
            'loss': minimum, 'scale_perturbation': delta, 'counts': counts,
            'rounding_certificate': result['rounding_certificate'], 'compiler_work': work,
            'constructor_work': {'orbit_sweeps': period, 'orbit_gates': period*(width-1),
                                 'encoded_bits': 2*width*period},
            'fast_constructor': False}


def membership_without_count_control():
    width = 4
    orbit = canonical_cycle(width, cap=100)
    p = len(orbit)
    values, prefix = {encode_catalan(orbit[0]): Fraction(0)}, Fraction(0)
    for t in range(1, p):
        j = t-1
        prefix += 1+Fraction(6*j*(p-j), p*(p*p-1))
        values[encode_catalan(orbit[t])] = prefix-p-1
    model = weighted_trie(values)
    result = compile_rounded_potential(width, model)
    cert = result['rounding_certificate']
    assert cert['membership_certified'] and not result['counts_certified']
    assert result['potential']['loss'] == Fraction(2, 35)
    assert result['potential']['period_readout'] == 7
    root, canonical = orbit[0], set(orbit)
    checked = 0
    for x in states(width):
        gx = (evaluate_word(model, encode_catalan(sweep(x)))
              -evaluate_word(model, encode_catalan(x))+7*int(x == root))
        assert (gx > Fraction(1, 2)) == (x in canonical)
        checked += 1
    return {'width': width, 'true_period': p, 'period_readout': 7,
            'loss': Fraction(2, 35), 'membership_certified': True,
            'counts_certified': False, 'comparison_states': checked,
            'constructor_orbit_sweeps': p, 'fast_constructor': False,
            'compiler_work': result['potential']['work']}


def pair_dual_control(width):
    """Check the new residual identity on a literal canonical prefix."""
    trade = phase_trade()
    horizon = max(t for t, _ in trade)
    root = (width,)+(0,)*(width-1)
    history = [root]
    for _ in range(width-1+horizon+1):
        history.append(sweep(history[-1]))
    assert history[width-1] == (1,)*width
    assert root not in history[1:]
    rows = {t: history[width-1+t] for t, _ in trade}
    check = pair_cancellation(rows, trade)
    assert check['cancels']

    def potential(state):
        cells = augmented_cells(state)
        # Arbitrary nonlinear values on distant augmented pairs.
        return sum((i+1)*(j+2)*((a+2*s+3*b*b-t*t) % 17-8)
                   for i, (a, s) in enumerate(cells)
                   for j, (b, t) in enumerate(cells) if i < j)

    h = [potential(state) for state in history]
    period_readout = 1+h[0]-h[1]
    g = [h[i+1]-h[i]+period_readout*int(i == 0) for i in range(len(h)-1)]
    residual = [g[i+1]-g[i] for i in range(len(g)-1)]
    c = [sum(d for t, d in trade if t > s) for s in range(horizon)]
    a = [sum(c[j+1:]) for j in range(horizon)]
    coefficients = [sum(c)]*(width-1)+a
    assert len(coefficients) == len(residual)
    assert sum(d*h[width-1+t] for t, d in trade) == 0
    assert sum(c[s]*(g[width-1+s]-1) for s in range(horizon)) == -4
    assert sum(a*b for a, b in zip(coefficients, residual)) == -4
    energy = sum(r*r for r in residual)
    floor = pair_loss_floor(width)
    assert energy >= floor['loss_lower_bound']
    assert floor['excludes_rounding_certificate']
    assert floor['excludes_membership_certificate']
    return {**floor, 'dual_residual_sum': -4, 'observed_prefix_energy': energy,
            'pair_cancellation': check,
            'validation_work': {'literal_sweeps': len(history)-1,
                                'literal_gates': (len(history)-1)*(width-1),
                                'pair_feature_evaluations': len(history)*width*(width-1)//2}}


def audit():
    constant = compile_rounded_potential(50, constant_model())
    assert constant['potential']['loss'] == 2
    assert not constant['counts_certified']
    return record({
        'theorem': 'Small positive global loss certifies exact period and terminal count by rounding; augmented-pair potentials have an inverse-linear loss floor at widths 16q,16q+1,16q+2',
        'independent_cycle_checks': cycle_checks(),
        'sharpness_controls': [sharpness_control(p, delta)
                               for p in (2, 3, 6, 17, 100)
                               for delta in (Fraction(49, 100), Fraction(1, 2), 1, -1)],
        'paid_model_controls': [paid_model_control(n) for n in (1, 2, 4, 8, 12)],
        'positive_minimum_synthesis_control': paid_model_control(4, synthesize=True),
        'membership_without_count_control': membership_without_count_control(),
        'pair_dual_controls': [pair_dual_control(n) for n in (16, 17, 18, 32, 33, 34, 64, 130)],
        'constant_average_loss_control': {
            'width': 50, 'loss': 2, 'average_loss': Fraction(2, catalan_number(50)),
            'readout': constant['potential']['period_readout'],
            'counts_certified': constant['counts_certified'],
            'compiler_work': constant['potential']['work']},
        'limits': 'No new uniform feature constructor or general nonlinear solver. Positive model controls pay for the full canonical orbit. A failed readout-dependent rounding test is inconclusive.'})


if __name__ == '__main__':
    import sys
    destination = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('results/approximate-potential-counting.json')
    result = audit()
    destination.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'saved': str(destination),
                      'cycle_checks': result['independent_cycle_checks'],
                      'paid_models': len(result['paid_model_controls']),
                      'pair_dual_checks': len(result['pair_dual_controls'])}, sort_keys=True))
