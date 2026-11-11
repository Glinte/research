"""Paid supplied-period controls, including exact intervals at large times."""

from fractions import Fraction
import hashlib
import json
from pathlib import Path

from positive_rounded_counter import build_clock, certified_count


def model_record(period, *, max_phases=2048):
    model = build_clock(period, max_phases=max_phases)
    rate = model.progress_probability
    return dict(period_supplied=period, period_bits=period.bit_length(),
                phases=model.phases, linear_dimension=model.dimension,
                progress_probability=rate, expected_reward_rate=Fraction(1, period),
                mean_activation=model.mean_activation,
                overshoot_certificate=model.overshoot_bound,
                rounding_margin_lower_bound=model.margin,
                construction_residual_weights=model.phases,
                progress_parameter_bits=max(rate.numerator.bit_length(), rate.denominator.bit_length()),
                overshoot_certificate_bits=max(model.overshoot_bound.numerator.bit_length(),
                                              model.overshoot_bound.denominator.bit_length()))


def audit():
    root = Path(__file__).resolve().parent
    periods = (1, 2, 3, 64, 128, 129, 130, 257, 466, 2048,
               2**16, 2**32, 2**64, 2**128, 2**256)
    models = [model_record(period) for period in periods]
    cases = []
    for period in periods[:13]:
        for time in sorted(set((0, 1, period-1, period, period+1, 2*period-1, 2*period))):
            cases.append((period, time))
    cases += [(257, 2**128+17), (2048, 2**256+3),
              (257, 2**4096+13), (2**32, 2**64+29),
              (2**64, 2**128+17), (257, 10**60*257-1)]
    evaluations = []
    for period, time in cases:
        result = certified_count(period, time)
        assert result['count'] == time//period
        result['time_bits'] = time.bit_length()
        result['largest_interval_denominator_bits'] = max(
            result['lower'].denominator.bit_length(), result['upper'].denominator.bit_length())
        if period == 257 and time == 2**128+17:
            # q=83/128; the unexpanded exact constant coefficient is q^t.
            result['literal_constant_coefficient_denominator_bits'] = 7*time+1
            result['literal_denominator_materialized'] = False
        evaluations.append(result)

    previous = json.loads((root/'results/linear-orbit-obstruction.json').read_text())
    canonical = []
    for record in previous['records']:
        if record['width'] not in (3, 16, 35, 50):
            continue
        period = record['period']
        model = model_record(period)
        outputs = []
        for time in (period-1, period, 2*period-1, 2*period):
            result = certified_count(period, time)
            assert result['count'] == time//period
            outputs.append(result)
        canonical.append(dict(width=record['width'], model=model, evaluations=outputs,
                              period_source='previous paid linear-orbit audit; not discovered here'))

    all_evaluations = evaluations+[r for case in canonical for r in case['evaluations']]
    sources = ('positive-rounded-counter.md', 'positive_rounded_counter.py',
               'positive_rounded_counter_audit.py', 'test_positive_rounded_counter.py',
               'snaperz.py', 'results/linear-orbit-obstruction.json')
    return dict(scope='positive recurrent rounded clocks with p supplied; no Snaperz period constructor',
                construction_controls=models, certified_evaluations=evaluations,
                canonical_supplied_period_controls=canonical,
                totals=dict(certified_queries=len(all_evaluations),
                            polynomial_products=sum(r['polynomial_products'] for r in all_evaluations),
                            integer_scalar_products=sum(r['scalar_products'] for r in all_evaluations),
                            coefficient_roundings=sum(r['coefficient_roundings'] for r in all_evaluations),
                            residual_weight_evaluations=sum(r['residual_weight_evaluations'] for r in all_evaluations),
                            literal_model_steps=0,
                            maximum_time_bits=max(r['time'].bit_length() for r in all_evaluations),
                            maximum_precision_bits=max(r['precision_bits'] for r in all_evaluations)),
                sources={name: hashlib.sha256((root/name).read_bytes()).hexdigest() for name in sources})


if __name__ == '__main__':
    result = audit()
    output = Path(__file__).resolve().parent/'results/positive-rounded-counter.json'
    output.write_text(json.dumps(result, indent=2, default=str)+'\n')
    print(json.dumps(dict(output=str(output), totals=result['totals'],
                         construction_controls=len(result['construction_controls']),
                         canonical_controls=len(result['canonical_supplied_period_controls'])), indent=2))
