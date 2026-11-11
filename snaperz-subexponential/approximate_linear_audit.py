"""Reproducible costed controls; floating-point results are not certificates."""

from fractions import Fraction
import hashlib
import json
from pathlib import Path

from approximate_linear_counting import (root_error_bound, sample_budget,
                                         sample_counter)
from snaperz import reference_count


def numerical_control(period, *, samples=None, seed=203, full=True):
    model = sample_counter(period, samples=samples, seed=seed)
    times = (range(period) if full else sorted(set(
        [0, 1, 2, period//3, period//2, period-2, period-1]
        + [(i*104729) % period for i in range(1, 10)])))
    residuals = {t: model.residual(t) for t in times}
    errors = {t: value-((period-t)/period if t else 0)
              for t, value in residuals.items()}
    result = dict(period_supplied=period, seed=seed, samples=model.samples,
                  independent_rotation_blocks=len(model.terms),
                  real_dimension=model.dimension, sampled_residues=len(errors),
                  full_residue_scan=full,
                  maximum_observed_residual_error=max(map(abs, errors.values())),
                  certified_interval_arithmetic=False,
                  sampled_model_has_budget_guarantee_in_exact_reals=samples is None,
                  cost=dict(random_frequency_draws=model.samples,
                            coefficient_evaluations=len(model.terms),
                            trigonometric_summands=len(errors)*len(model.terms)),
                  compressed_terms_sha256=hashlib.sha256(repr(model.terms).encode()).hexdigest())
    if full:
        outputs = [1/period+residuals[(t+1) % period]-residuals[t]
                   for t in range(period)]
        result.update(root_amplitude=outputs[0],
                      false_absolute_weight=sum(abs(value) for value in outputs[1:]),
                      signed_lap_root_count=sum(outputs),
                      all_counts_round_correctly=max(map(abs, errors.values())) < 0.5)
        assert result['all_counts_round_correctly']
    return result


def audit():
    sharp = []
    for period in range(1, 129):
        for divisor in range(1, period+1):
            if period % divisor:
                continue
            result = root_error_bound([int(t % divisor == 0)
                                       for t in range(1, 2*period)])
            assert result['dimension_lower_bound'] == divisor
            assert result['maximum_window_false_weight'] == period//divisor-1
            sharp.append(dict(period=period, model_dimension=divisor,
                              false_weight=period//divisor-1))
    canonical = []
    for width in (1, 3, 8, 10, 16):
        exact = reference_count(width)
        record = numerical_control(exact['period'])
        record.update(width=width, exact_reference=exact,
                      paid_period_discovery_sweeps=exact['period'],
                      paid_period_discovery_gates=(width-1)*exact['period'])
        canonical.append(record)
    escape = numerical_control(2048, samples=512)
    assert escape['real_dimension'] == 465 < 2048
    assert escape['false_absolute_weight'] > 99
    budgets = [sample_budget(2**bits) for bits in (8, 16, 32, 64, 128, 256)]
    source_names = ('approximate-linear-counting.md', 'approximate_linear_counting.py',
                    'approximate_linear_audit.py', 'test_approximate_linear_counting.py',
                    'snaperz.py', 'test_linear_orbit_obstruction.py')
    root = Path(__file__).resolve().parent
    return dict(scope='error-budget lower bounds and controls given a supplied period; no new canonical counter',
                sharp_comb_controls=dict(cases=len(sharp), maximum_period=128,
                    equality_verified_in_every_case=True,
                    scalar_outputs_checked=sum(2*r['period']-1 for r in sharp),
                    examples=[r for r in sharp if r['period'] in (1, 12, 128)]),
                canonical_paid_controls=canonical,
                rounded_cumulative_escape=escape,
                large_period_spot_control=numerical_control(2**24, full=False),
                large_period_budget_only=budgets,
                sources={name: hashlib.sha256((root/name).read_bytes()).hexdigest()
                         for name in source_names})


if __name__ == '__main__':
    result = audit()
    path = Path(__file__).resolve().parent/'results/approximate-linear-counting.json'
    path.write_text(json.dumps(result, indent=2,
                              default=lambda value: str(value) if isinstance(value, Fraction)
                              else (_ for _ in ()).throw(TypeError(type(value).__name__)))+'\n')
    print(json.dumps(dict(result_file=str(path),
                         sharp_controls=result['sharp_comb_controls']['cases'],
                         canonical_controls=len(result['canonical_paid_controls']),
                         escape=result['rounded_cumulative_escape'],
                         large_period_spot_control=result['large_period_spot_control']), indent=2))
