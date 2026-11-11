"""Exact finite checks of variation bounds and positive stochastic controls."""

from fractions import Fraction
from itertools import product

import pytest

from monotone_rounded_clock import (absorption_distribution, cumulative_profile,
    deterministic_delay, geometric_rounding_control, required_negative_variation,
    variation_bound)
from test_linear_orbit_obstruction import rational_rank


def test_variation_theorem_against_exact_increment_matrix_ranks():
    for period in range(1, 4):
        for errors in product((-Fraction(1, 4), 0, Fraction(1, 4)), repeat=2*period):
            values = [t//period+error for t, error in enumerate(errors)]
            profile = cumulative_profile(values)
            differences = [b-a for a, b in zip(values, values[1:])]
            matrix = [[differences[period+i-j-1] for j in range(period)]
                      for i in range(period)]
            rank = rational_rank(matrix)
            assert profile['uniform_error_dimension_bound']['dimension_lower_bound'] <= rank
            assert profile['increment_rank_bound']['dimension_lower_bound'] <= rank


def test_monotone_fixed_margin_and_strict_full_rank_thresholds():
    for period in range(1, 101):
        assert variation_bound(period, Fraction(1, 4))['dimension_lower_bound'] == (period+2)//3
        assert variation_bound(period, Fraction(1, 8))['dimension_lower_bound'] == period
        assert variation_bound(period, Fraction(1, 6))['strict_full_rank'] is False
        assert variation_bound(period, Fraction(1, 6), initial_zero=True)['strict_full_rank'] is True
        assert variation_bound(period, Fraction(1, 4), initial_zero=True)['dimension_lower_bound'] == (2*period+4)//5


def test_required_variation_and_error_margin_are_explicit():
    for period in range(2, 40):
        for dimension in range(1, period):
            epsilon = Fraction(1, 4)
            negative = required_negative_variation(period, dimension, epsilon)
            bound = variation_bound(period, epsilon, negative)
            assert bound['dimension_lower_bound'] <= dimension
            if negative:
                assert variation_bound(period, epsilon, negative/2)['dimension_lower_bound'] > dimension
    exact = cumulative_profile([0, 0, 0, 1, 1, 1])
    assert exact['monotone'] and exact['uniform_absolute_error'] == 0
    assert exact['increment_rank_bound']['dimension_lower_bound'] == 3


def path_absorption(matrix, initial, horizon):
    probabilities = [Fraction(0)]*horizon
    def visit(state, mass, time):
        if time == horizon:
            return
        probabilities[time] += mass*(1-sum(matrix[state]))
        for next_state, probability in enumerate(matrix[state]):
            if probability:
                visit(next_state, mass*probability, time+1)
    for state, mass in enumerate(initial):
        if mass:
            visit(state, Fraction(mass), 0)
    return tuple(probabilities)


def test_absorption_bound_exhaustively_with_feedback_and_nontermination():
    rows = [tuple(Fraction(value, 2) for value in row)
            for row in product(range(3), repeat=2) if sum(row) <= 2]
    for matrix in product(rows, repeat=2):
        for initial in ((1, 0), (0, 1), (Fraction(1, 2), Fraction(1, 2))):
            result = absorption_distribution(matrix, initial, 20)
            assert all(t*value <= 2 for t, value in enumerate(result['probabilities'], 1))
            assert result['probabilities'][:5] == path_absorption(matrix, initial, 5)
    stuck = absorption_distribution(((1,),), (1,), 20)
    assert not any(stuck['probabilities'])
    assert stuck['surviving_state'] == (1,)


def test_deterministic_delays_attain_probability_bound_at_their_dimension():
    for period in range(1, 13):
        matrix, initial = deterministic_delay(period)
        result = absorption_distribution(matrix, initial, 2*period)
        expected = tuple(int(t == period) for t in range(1, 2*period+1))
        assert result['probabilities'] == expected
        assert sum(result['surviving_state']) == 0


def test_geometric_rounding_escape_has_exact_cutoff_and_shrinking_margin():
    for period in range(1, 65):
        control = geometric_rounding_control(period)
        q = control['q']
        assert q**(period-1) > Fraction(1, 2) > q**period
        assert Fraction(1, 10) < period*control['rounding_margin'] < Fraction(1, 2)
        if period <= 16:
            values = [1-q**t for t in range(2*period)]
            profile = cumulative_profile(values)
            assert profile['monotone']
            assert profile['uniform_absolute_error'] == control['uniform_error']
            assert profile['increment_rank_bound']['dimension_lower_bound'] == 1
            assert all(int(value >= Fraction(1, 2)) == int(t >= period)
                       for t, value in enumerate(values))
    assert geometric_rounding_control(2048)['verification_denominator_bits'] < 70000


def test_mean_hitting_time_is_not_a_concentrated_clock():
    for period in (5, 10, 20, 50):
        q = Fraction(period-1, period)
        result = absorption_distribution(((q,),), (1,), 2*period)
        assert 1/(1-q) == period
        assert result['probabilities'][period-1] < Fraction(1, period)
        cdf_before = sum(result['probabilities'][:period-1])
        assert cdf_before > Fraction(1, 2)


def test_invalid_promises_and_explicit_caps():
    for period in (0, -1, True, 1.5):
        with pytest.raises(ValueError):
            variation_bound(period, Fraction(1, 4))
    for epsilon in (-1, Fraction(1, 2), 0.25):
        with pytest.raises(ValueError):
            variation_bound(10, epsilon)
    with pytest.raises(ValueError):
        variation_bound(10, 0, -1)
    with pytest.raises(ValueError):
        cumulative_profile([0, 1, 1])
    for matrix in ((), ((2,),), ((-1,),), ((1, 0),)):
        with pytest.raises(ValueError):
            absorption_distribution(matrix, (1,), 2)
    with pytest.raises(ValueError):
        absorption_distribution(((1,),), (2,), 2)
    with pytest.raises(TimeoutError):
        absorption_distribution(((1,),), (1,), 20, max_steps=2)
    with pytest.raises(TimeoutError):
        geometric_rounding_control(2048, max_power_bits=100)
