"""Independent exact matrix checks and explicitly numerical Fourier controls."""

from cmath import exp
from fractions import Fraction
from itertools import product
from math import pi

import pytest

from approximate_linear_counting import (band_frequency, band_layout,
    fourier_coefficient, root_error_bound, sample_budget, sample_counter)
from test_linear_orbit_obstruction import rational_rank


def test_error_bounds_against_exact_matrix_ranks_without_periodicity():
    for period in range(1, 4):
        for values in product((Fraction(-1, 2), 0, Fraction(1, 2), 1),
                              repeat=2*period-1):
            matrix = [[values[period+i-j-1] for j in range(period)]
                      for i in range(period)]
            rank = rational_rank(matrix)
            result = root_error_bound(values)
            assert result['dimension_lower_bound'] <= rank
            if result['strict_full_rank']:
                assert rank == period


def test_cyclic_comb_controls_attain_trace_bound():
    for period in range(1, 61):
        for divisor in range(1, period+1):
            if period % divisor:
                continue
            result = root_error_bound([int(t % divisor == 0)
                                       for t in range(1, 2*period)])
            assert result['maximum_window_false_weight'] == period//divisor-1
            assert result['trace_rank_bound'] == divisor
            assert result['dimension_lower_bound'] == divisor


def test_small_total_error_forces_full_rank_including_signed_errors():
    for period in range(1, 41):
        values = [Fraction((-1)**t, 8*period) for t in range(1, 2*period)]
        values[period-1] = Fraction(3, 4)
        result = root_error_bound(values)
        assert result['total_absolute_error'] < 1
        assert result['dimension_lower_bound'] == period
        scaled = root_error_bound([-3*value for value in values])
        assert scaled['dimension_lower_bound'] == period
    assert root_error_bound([0, 0, 0])['dimension_lower_bound'] == 0


def test_band_sampler_partitions_frequencies_and_obeys_amplitude_bound():
    for period in range(2, 151):
        bands = (period//2).bit_length()
        seen = []
        probability = Fraction(0)
        for band in range(bands):
            low, high, size = band_layout(period, band)
            for index in range(size):
                frequency = band_frequency(period, band, index)
                seen.append(frequency)
                assert low <= min(frequency, period-frequency) <= high
                probability += Fraction(1, bands*size)
                assert abs(fourier_coefficient(period, frequency))*bands*size <= bands/2+1e-12
        assert sorted(seen) == list(range(1, period))
        assert probability == 1


def test_coefficients_against_independent_discrete_fourier_transform():
    for period in range(2, 41):
        for frequency in range(1, period):
            direct = sum((period-r)/period * exp(-2j*pi*frequency*r/period)
                         for r in range(1, period))/period
            assert abs(direct-fourier_coefficient(period, frequency)) < 1e-13


def test_integer_sample_budget_and_large_period_cost():
    for period in (1, 2, 3, 466, 2**24, 2**256):
        result = sample_budget(period)
        assert result['samples'] == 8*result['bands']**2*result['logarithm_upper_bound']
        assert 2**result['logarithm_upper_bound'] >= 2*period*2**8
    assert sample_budget(2**256)['dimension_upper_bound'] < 2**40


def test_rotation_recurrence_matches_direct_evaluation():
    model = sample_counter(31, samples=90, seed=9)
    coordinates = [coefficient for _, coefficient in model.terms]
    rotations = [exp(2j*pi*k/model.period) for k, _ in model.terms]
    for time in range(3*model.period):
        recurrence = (model.period-1)/(2*model.period)+sum(z.real for z in coordinates)
        assert abs(recurrence-model.residual(time)) < 1e-12
        coordinates = [z*rotation for z, rotation in zip(coordinates, rotations)]


def test_numerical_rounded_counter_controls_and_correlated_error_escape():
    for period in (1, 2, 3, 5, 6, 31):
        model = sample_counter(period, seed=203)
        for time in range(3*period):
            assert model.rounded_count(time) == (time+period-1)//period
        time = 2**200 + 17
        assert model.rounded_count(time) == (time+period-1)//period
    # Complete floating-point audit, not a rigorous interval certificate.
    model = sample_counter(2048, samples=512, seed=203)
    residuals = [model.residual(t) for t in range(model.period)]
    errors = [residuals[t]-(model.period-t)/model.period if t else residuals[0]
              for t in range(model.period)]
    assert model.dimension == 465 < model.period
    assert max(map(abs, errors)) < 0.22
    roots = [1/model.period+residuals[(t+1) % model.period]-residuals[t]
             for t in range(model.period)]
    assert sum(abs(value) for value in roots[1:]) > 99
    assert abs(sum(roots)-1) < 1e-12
    assert all(model.rounded_count(t) == int(t > 0) for t in range(model.period))


def test_explicit_caps_and_invalid_inputs():
    with pytest.raises(TimeoutError):
        sample_counter(2048, max_samples=1)
    for bad in (0, -1, True, 1.5):
        with pytest.raises(ValueError):
            sample_budget(bad)
    for values in ([], [0, 1], [0.0]):
        with pytest.raises(ValueError):
            root_error_bound(values)
    for error in (0, Fraction(1, 2), 0.25):
        with pytest.raises(ValueError):
            sample_budget(5, epsilon=error)
    with pytest.raises(ValueError):
        sample_counter(2**41)
    with pytest.raises(ValueError):
        sample_counter(1, samples=1)
    with pytest.raises(ValueError):
        sample_counter(2, samples=0)
    with pytest.raises(ValueError):
        band_frequency(3, 0, 2)
