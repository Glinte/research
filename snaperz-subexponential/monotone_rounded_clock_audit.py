"""Exact stochastic/variation audits and a labeled numerical Fourier comparison."""

from fractions import Fraction
import hashlib
from itertools import product
import json
from pathlib import Path

from approximate_linear_counting import sample_counter
from monotone_rounded_clock import (absorption_distribution, cumulative_profile,
    deterministic_delay, geometric_rounding_control, required_negative_variation,
    variation_bound)


def audit():
    root = Path(__file__).resolve().parent
    markov_cases = 0
    scalar_products = 0
    checked_atoms = 0
    tight = []
    for size in (1, 2):
        rows = [tuple(Fraction(value, 3) for value in row)
                for row in product(range(4), repeat=size) if sum(row) <= 3]
        starts = [tuple(int(i == j) for i in range(size)) for j in range(size)]
        starts += [tuple(Fraction(1, size) for _ in range(size))]
        for matrix in product(rows, repeat=size):
            for initial in set(starts):
                record = absorption_distribution(matrix, initial, 32)
                assert all(t*value <= size for t, value in enumerate(record['probabilities'], 1))
                markov_cases += 1
                checked_atoms += 32
                scalar_products += record['exact_scalar_products']
    for period in range(1, 17):
        matrix, initial = deterministic_delay(period)
        record = absorption_distribution(matrix, initial, 2*period)
        assert record['probabilities'][period-1] == 1
        assert sum(record['probabilities']) == 1
        tight.append(dict(period=period, nonabsorbing_states=period, hit_probability=1))
        scalar_products += record['exact_scalar_products']

    geometric = []
    for period in list(range(1, 65)) + [128, 256, 512, 1024, 2048]:
        record = geometric_rounding_control(period)
        assert record['rounding_margin']*period > Fraction(1, 10)
        assert record['rounding_margin']*period < Fraction(1, 2)
        geometric.append({key: value for key, value in record.items()
                          if key not in ('uniform_error', 'rounding_margin')}
                         | dict(uniform_error_decimal=float(record['uniform_error']),
                                rounding_margin_decimal=float(record['rounding_margin']),
                                margin_times_period_decimal=float(record['rounding_margin']*period)))

    model = sample_counter(2048, samples=512, seed=203)
    residuals = [model.residual(t) for t in range(model.period)]
    curve = []
    for t in range(2*model.period):
        quotient, remainder = divmod(t+1, model.period)
        value = quotient+remainder/model.period+residuals[remainder]-1
        curve.append(Fraction.from_float(value))
    profile = cumulative_profile(curve)
    repaired = []
    maximum = curve[0]
    for value in curve:
        maximum = max(maximum, value)
        repaired.append(maximum)
    repair_profile = cumulative_profile(repaired)
    assert profile['uniform_absolute_error'] < Fraction(1, 4)
    assert repair_profile['uniform_absolute_error'] <= profile['uniform_absolute_error']
    assert repair_profile['monotone']
    assert repair_profile['uniform_error_dimension_bound']['dimension_lower_bound'] > model.dimension
    numerical = dict(period_supplied=model.period, sampled_model_dimension=model.dimension,
                     interpretation='exact rational diagnostics of sampled binary-float values; not a certified real Fourier trace',
                     rotation_recurrence_certified=False,
                     cumulative_profile=profile, running_maximum_profile=repair_profile,
                     required_negative_variation_at_quarter_error=required_negative_variation(
                         model.period, model.dimension, Fraction(1, 4)),
                     cost=dict(sampled_frequencies=model.samples,
                               trigonometric_summands=model.period*len(model.terms),
                               cumulative_values=2*model.period,
                               running_maximum_comparisons=2*model.period))

    previous = json.loads((root/'results/linear-orbit-obstruction.json').read_text())
    canonical = []
    for record in previous['records']:
        if record['width'] not in (3, 16, 28, 35, 50):
            continue
        period = record['period']
        canonical.append(dict(width=record['width'], supplied_period=period,
                              quarter_error=variation_bound(period, Fraction(1, 4)),
                              eighth_error=variation_bound(period, Fraction(1, 8)),
                              quarter_error_absorption_states=(period+1)//2,
                              source='previous paid exact linear-orbit audit; no new period discovery'))

    sources = ('monotone-rounded-clock-obstruction.md', 'monotone_rounded_clock.py',
               'monotone_rounded_clock_audit.py', 'test_monotone_rounded_clock.py',
               'approximate_linear_counting.py', 'test_linear_orbit_obstruction.py',
               'results/linear-orbit-obstruction.json')
    return dict(scope='scoped monotonicity obstruction, not a canonical counter',
                stochastic_audit=dict(chains_and_starts=markov_cases,
                                      exact_atoms_checked=checked_atoms,
                                      scalar_products_including_delay_controls=scalar_products),
                deterministic_delay_controls=tight, geometric_rounding_controls=geometric,
                numerical_signed_comparison=numerical, canonical_bound_examples=canonical,
                sources={name: hashlib.sha256((root/name).read_bytes()).hexdigest() for name in sources})


if __name__ == '__main__':
    result = audit()
    output = Path(__file__).resolve().parent/'results/monotone-rounded-clock.json'
    output.write_text(json.dumps(result, indent=2, default=str)+'\n')
    profile = result['numerical_signed_comparison']
    print(json.dumps(dict(output=str(output), stochastic=result['stochastic_audit'],
                         geometric_controls=len(result['geometric_rounding_controls']),
                         sampled_model_dimension=profile['sampled_model_dimension'],
                         negative_variation=float(profile['cumulative_profile']['negative_variation']),
                         repaired_error=float(profile['running_maximum_profile']['uniform_absolute_error']),
                         repaired_dimension_bound=profile['running_maximum_profile'][
                             'uniform_error_dimension_bound']['dimension_lower_bound']), indent=2))
