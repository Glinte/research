"""Positive recurrent counter controls with a period supplied as input.

Certified dyadic evaluation avoids denominators whose bit length grows
linearly in the requested time. This module does not discover a period.
"""

from dataclasses import dataclass
from fractions import Fraction


def _integer(value, name, minimum=1):
    if type(value) is not int or value < minimum:
        raise ValueError(f'{name} must be an integer at least {minimum}')


@dataclass(frozen=True)
class PositiveClock:
    period: int
    phases: int
    progress_probability: Fraction
    initial_transient: tuple
    overshoot_bound: Fraction

    @property
    def mean_activation(self):
        return Fraction(self.period-1, 2)

    @property
    def dimension(self):
        return self.phases+2  # transient probabilities, active probability, reward

    @property
    def margin(self):
        return (Fraction(1, 2)-self.overshoot_bound)/self.period

    def residual_weights(self):
        nonzero = [(i, value) for i, value in enumerate(self.initial_transient) if value]
        return tuple(sum(value*max(0, self.phases-i-j) for i, value in nonzero)
                     / self.progress_probability for j in range(self.phases))


def build_clock(period, *, max_phases=1024):
    _integer(period, 'period')
    _integer(max_phases, 'max_phases', 0)
    phases = period//2 if period <= 128 else 5*(period-1).bit_length()
    if phases > max_phases:
        raise TimeoutError('clock construction exceeds explicit phase cap')
    if period <= 128:
        initial = [Fraction(0)]*phases
        if phases:
            initial[0] = Fraction(1) if period % 2 else Fraction(1, 2)
            if not period % 2 and phases > 1:
                initial[1] = Fraction(1, 2)
        model = PositiveClock(period, phases, Fraction(1), tuple(initial), Fraction(0))
    else:
        rate = Fraction(2*phases, period-1)
        assert 0 < rate <= 1
        bound = Fraction(period-1, phases)*Fraction(3, 4)**phases
        assert bound < Fraction(1, 4)
        model = PositiveClock(period, phases, rate,
                              (Fraction(1),)+(Fraction(0),)*(phases-1), bound)
    weights = model.residual_weights()
    assert (weights[0] if weights else 0) == model.mean_activation
    assert all(0 <= value <= model.mean_activation for value in weights)
    return model


def _multiply_lower(left, right, scale):
    """Truncated convolution, with each output rounded down to 1/scale."""
    size = len(left)
    totals = [0]*size
    products = 0
    for i, first in enumerate(left):
        if first:
            for j in range(size-i):
                if right[j]:
                    totals[i+j] += first*right[j]
                    products += 1
    result = [value//scale for value in totals]
    assert sum(result) <= scale
    return result, products


def _rounded(value):
    return (2*value.numerator+value.denominator)//(2*value.denominator)


def certified_count(period, time, *, max_phases=1024, max_scalar_products=10000000,
                    max_precision_bits=16384):
    """Return an exact rounded expectation, conditional only on supplied p.

    No period-length loop, literal time loop, or quotient time//period is
    used to evaluate the model. Integer division would be simpler given p;
    this routine verifies the compact-positive-clock representation claim.
    """
    _integer(time, 'time', 0)
    _integer(max_scalar_products, 'max_scalar_products', 0)
    _integer(max_precision_bits, 'max_precision_bits')
    model = build_clock(period, max_phases=max_phases)
    size = model.phases
    if not time or not size:
        answer = 0 if not time else time  # size zero occurs only at p=1
        return dict(status='certified', period_supplied=period, time=time, count=answer,
                    lower=Fraction(answer), upper=Fraction(answer), dimension=model.dimension,
                    margin=model.margin, precision_bits=0, polynomial_products=0,
                    scalar_products=0, coefficient_roundings=0,
                    residual_weight_evaluations=size, literal_model_steps=0)
    products = time.bit_length()+time.bit_count()-2
    upper_work = products*size*(size+1)//2
    if upper_work > max_scalar_products:
        raise TimeoutError('polynomial powering exceeds explicit scalar-product cap')
    bits = (32*(2*time+1)*size*(period+1)).bit_length()
    if bits > max_precision_bits:
        raise TimeoutError('dyadic precision exceeds explicit bit cap')
    scale = 1 << bits
    rate = model.progress_probability
    base = [0]*size
    base[0] = int((1-rate)*scale)
    if size > 1:
        base[1] = int(rate*scale)
    base_error = size  # error in units of 1/scale
    result = None
    result_error = 0
    remaining = time
    work = 0
    calls = 0
    while remaining:
        if remaining & 1:
            if result is None:
                result = base.copy()
                result_error = base_error
            else:
                result, count = _multiply_lower(result, base, scale)
                result_error += base_error+size
                work += count
                calls += 1
        remaining >>= 1
        if remaining:
            base, count = _multiply_lower(base, base, scale)
            base_error = 2*base_error+size
            work += count
            calls += 1
    assert calls == products
    assert result_error <= (2*time-1)*size
    assert work <= upper_work
    weights = model.residual_weights()
    residual_lower = sum(coefficient*weight for coefficient, weight in zip(result, weights))/scale
    residual_upper = min(model.mean_activation,
                         residual_lower+Fraction(result_error, scale)*model.mean_activation)
    lower = (time-model.mean_activation+residual_lower)/period
    upper = (time-model.mean_activation+residual_upper)/period
    assert 0 <= upper-lower < Fraction(1, 64*period)
    low_count, high_count = _rounded(lower), _rounded(upper)
    if low_count != high_count:
        raise ArithmeticError('certified interval crossed a rounding threshold')
    return dict(status='certified', period_supplied=period, time=time, count=low_count,
                lower=lower, upper=upper, dimension=model.dimension, margin=model.margin,
                overshoot_bound=model.overshoot_bound, precision_bits=bits,
                polynomial_products=calls, scalar_products=work,
                scalar_product_preflight_bound=upper_work,
                coefficient_roundings=size*calls+min(size, 2),
                residual_weight_evaluations=2*size,
                l1_error_units=result_error, literal_model_steps=0)
