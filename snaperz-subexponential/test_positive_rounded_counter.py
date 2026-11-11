"""Independent stochastic evolution and certified arithmetic controls."""

from fractions import Fraction
from random import Random

import pytest

from positive_rounded_counter import _multiply_lower, build_clock, certified_count
from snaperz import reference_count


def literal_expectations(model, horizon):
    state = list(model.initial_transient)+[Fraction(1)-sum(model.initial_transient)]
    reward = Fraction(0)
    values = [reward]
    rate = model.progress_probability
    for _ in range(horizon):
        reward += state[-1]/model.period
        new = [Fraction(0)]*len(state)
        new[-1] = state[-1]
        for i in range(model.phases):
            new[i] += (1-rate)*state[i]
            new[i+1] += rate*state[i]
        state = new
        assert sum(state) == 1
        values.append(reward)
    return values


def test_small_clock_initialization_mean_and_exact_reward_paths():
    for period in range(1, 41):
        model = build_clock(period)
        assert sum(model.initial_transient) <= 1
        assert model.overshoot_bound == 0
        values = literal_expectations(model, 3*period)
        assert values[0] == 0
        assert all(a <= b for a, b in zip(values, values[1:]))
        for time, value in enumerate(values):
            assert abs(value-time//period) <= Fraction(1, 2)-model.margin
            assert (2*value.numerator+value.denominator)//(2*value.denominator) == time//period


def test_large_clock_tail_certificate_and_logarithmic_size():
    for period in (129, 130, 257, 466, 2048, 2**16, 2**64, 2**128):
        model = build_clock(period)
        d = 5*(period-1).bit_length()
        assert model.phases == d
        assert d/model.progress_probability == model.mean_activation
        assert model.overshoot_bound == Fraction(period-1, d)*Fraction(3, 4)**d
        assert model.overshoot_bound < Fraction(1, 4)
        assert model.margin >= Fraction(1, 4*period)
        assert model.dimension <= 10*(period-1).bit_length()+2


def test_certified_intervals_against_independent_exact_stochastic_trace():
    for period in (2, 3, 7, 64, 128, 129, 130, 257):
        values = literal_expectations(build_clock(period), 2*period+1)
        for time in sorted(set((0, 1, period//2, period-1, period, period+1,
                                2*period-1, 2*period, 2*period+1))):
            result = certified_count(period, time)
            assert result['lower'] <= values[time] <= result['upper']
            assert result['count'] == time//period
            assert result['literal_model_steps'] == 0
        assert all(a <= b for a, b in zip(values, values[1:]))


def test_rounded_convolution_is_a_lower_bound_with_charged_error():
    rng = Random(628)
    for size in range(1, 11):
        for _ in range(30):
            scale = 1024
            left = [rng.randrange(scale//size+1) for _ in range(size)]
            right = [rng.randrange(scale//size+1) for _ in range(size)]
            result, work = _multiply_lower(left, right, scale)
            exact = [sum(Fraction(left[i]*right[k-i], scale**2) for i in range(k+1))
                     for k in range(size)]
            assert all(Fraction(value, scale) <= target for value, target in zip(result, exact))
            assert sum(target-Fraction(value, scale) for value, target in zip(result, exact)) < Fraction(size, scale)
            assert sum(result) <= scale
            assert work <= size*(size+1)//2


def test_large_binary_times_do_not_materialize_large_denominators():
    for period, time in ((257, 2**128+17), (2048, 2**256+3),
                         (257, 2**4096+13), (2**32, 2**64+29)):
        result = certified_count(period, time)
        assert result['count'] == time//period
        assert result['precision_bits'] < period.bit_length()+time.bit_length()+32
        assert result['upper']-result['lower'] < Fraction(1, 64*period)
        assert result['literal_model_steps'] == 0
        assert result['lower'].denominator.bit_length() < result['precision_bits']+2*period.bit_length()+32


def test_canonical_periods_are_explicitly_supplied_controls():
    for width in range(1, 11):
        period = reference_count(width)['period']
        for time in (period-1, period, 2*period, 5*period-1):
            result = certified_count(period, time)
            assert result['period_supplied'] == period
            assert result['count'] == time//period


def test_invalid_inputs_and_all_resource_caps_fail_explicitly():
    for period in (0, -1, True, 2.0):
        with pytest.raises(ValueError):
            build_clock(period)
    for time in (-1, True, 2.0):
        with pytest.raises(ValueError):
            certified_count(5, time)
    with pytest.raises(TimeoutError):
        build_clock(129, max_phases=1)
    with pytest.raises(TimeoutError):
        certified_count(129, 1000, max_scalar_products=1)
    with pytest.raises(TimeoutError):
        certified_count(129, 1000, max_precision_bits=2)
    assert certified_count(1, 2**256, max_phases=0)['count'] == 2**256
    assert certified_count(129, 0, max_scalar_products=0)['count'] == 0
