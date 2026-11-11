from fractions import Fraction

import pytest

from pair_charge_clock import (NEW_TRADE, block_pair_cancellation, evaluate_potential,
                               fit_paid_phase, lifted_state, pair_cancellation,
                               pair_clock_requirement, phase_trade, transfer_until_failure)
from pair_marginal_obstruction import INTEGER_DELTA, canonical_cycle, initial_history
from snaperz import sweep


def test_integral_trade_cancels_every_prefix_aware_pair():
    history = initial_history(16, 435)
    trade = phase_trade()
    assert len(trade) == 14 and sum(c for _, c in trade) == 0
    assert sum(t*c for t, c in trade) == 4
    assert sum(t*c for t, c in NEW_TRADE) == 236
    assert sum(t*c for t, c in INTEGER_DELTA) == -36
    assert pair_cancellation(history, trade)['cancels']
    changed = ((trade[0][0], trade[0][1]+1),)+trade[1:]
    assert not pair_cancellation(history, changed)['cancels']
    for delta, cuts, masses in ((NEW_TRADE, (8, 11), [8, 6, 2]),
                                (INTEGER_DELTA, (5, 11), [6, 8, 2])):
        assert block_pair_cancellation(history, delta, cuts)['masses'] == masses


def test_literal_lifts_and_augmented_pair_cancellation_across_copies():
    history = initial_history(16, 435)
    assert all(x[-1] == 0 for x in history[1:])
    assert max(x[0] for x in history) < 16
    for width in (16, 17, 18, 32, 33, 34):
        state = (1,)*width
        for t in range(436):
            assert state == lifted_state(width, t, history)
            assert state[0] < width
            if t < 435:
                state = sweep(state)
        rows = {t: lifted_state(width, t, history) for t, _ in phase_trade()}
        assert pair_cancellation(rows, phase_trade())['cancels']


def test_necessary_clock_condition_charges_the_entire_missing_prime_power():
    assert not pair_clock_requirement(16, 466, (1 << 100,))['passes_necessary_condition']
    good = pair_clock_requirement(16, 466, (233,))
    assert good['required_clock_divisor'] == 233 and good['passes_necessary_condition']
    assert not good['simulation_constructed'] and not good['canonical_period_verified']
    # A synthetic numerical control, not an asserted canonical period.
    assert pair_clock_requirement(16, 512)['required_clock_divisor'] == 512
    for width, period in ((15, 466), (19, 466), (True, 466), (16, 450)):
        with pytest.raises(ValueError):
            pair_clock_requirement(width, period)


@pytest.fixture(scope='module')
def paid_fit():
    return fit_paid_phase()


def test_third_order_fit_exactly_interpolates_the_paid_canonical_lap(paid_fit):
    fit = paid_fit
    assert fit['status'] == 'fits_paid_source'
    assert fit['source_sweeps'] == fit['source_period'] == fit['row_rank_so_far'] == 466
    assert fit['arbitrary_source_label_interpolation'] and not fit['fast_constructor']
    assert fit['terms_by_arity'] == [1, 55, 198, 204]
    orbit = canonical_cycle(16)
    values = [evaluate_potential(fit['terms'], state) for state in orbit]
    assert values == [Fraction(t-466 if t else 0) for t in range(466)]
    assert all(466*int(state[0] == 16)+evaluate_potential(fit['terms'], sweep(state))-value == 1
               for state, value in zip(orbit, values))


def test_transfer_passes_a_long_prefix_then_fails_away_from_the_root(paid_fit):
    terms = paid_fit['terms']
    failures = [transfer_until_failure(terms, width) for width in (32, 48, 64)]
    assert all(r['status'] == 'failed' and r['first_failure_sweep'] == 437
               and r['observed_increment'] == '-1359' and not r['input_is_root'] for r in failures)
    history = initial_history(16, 435)
    seed = history[435]+history[435][:2]
    first = sweep(seed)
    second = sweep(first)
    assert evaluate_potential(terms, first)-evaluate_potential(terms, seed) == 1
    assert evaluate_potential(terms, second)-evaluate_potential(terms, first) == -1359
    # Only the first 16 outputs are determined after two sweeps of 18 cells.
    assert all(second[:16] == row['output_prefix'][:16] for row in failures)
    assert transfer_until_failure(terms, 32, max_sweeps=100)['status'] == 'inconclusive'


def test_caps_and_small_positive_control_do_not_become_false_claims():
    result = fit_paid_phase(3, degree=1)
    assert result['status'] == 'fits_paid_source' and result['source_sweeps'] == 5
    assert fit_paid_phase(3, max_elimination_updates=0)['status'] == 'inconclusive'
    assert fit_paid_phase(3, max_features=1)['status'] == 'inconclusive'
    with pytest.raises(TimeoutError):
        fit_paid_phase(16, max_sweeps=10)
    with pytest.raises(ValueError):
        evaluate_potential(((((4, 1),), Fraction(1)),), (1, 1))
