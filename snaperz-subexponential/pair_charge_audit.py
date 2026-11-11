"""Reproduce the integral pair-charge certificate and paid learning control."""

import hashlib
import json
from pathlib import Path

from pair_charge_clock import (BASE_HORIZON, NEW_TRADE, block_pair_cancellation,
                               evaluate_potential, fit_paid_phase, lifted_state,
                               pair_cancellation, pair_clock_requirement, phase_trade,
                               transfer_until_failure)
from pair_marginal_obstruction import INTEGER_DELTA, initial_history
from snaperz import sweep


def audit():
    history = initial_history(16, BASE_HORIZON)
    assert all(x[-1] == 0 for x in history[1:])
    assert max(x[0] for x in history) <= 15
    trade = phase_trade()
    assert sum(c for _, c in trade) == 0
    assert sum(t*c for t, c in trade) == 4
    components = []
    for name, delta, cuts in (('old_cube', INTEGER_DELTA, (5, 11)),
                              ('new_twelve_state_trade', NEW_TRADE, (8, 11))):
        block_check = block_pair_cancellation(history, delta, cuts)
        pair_check = pair_cancellation(history, delta)
        assert pair_check['cancels']
        components.append({'name': name, 'trade': delta,
                           'time_moment': sum(t*c for t, c in delta),
                           'block_certificate': block_check,
                           'augmented_pair_certificate': pair_check,
                           'states': {t: history[t] for t, _ in delta}})

    lifts = []
    for q in (1, 2, 4, 8):
        for remainder in (0, 1, 2):
            n = 16*q+remainder
            state = (1,)*n
            for t in range(BASE_HORIZON+1):
                assert state == lifted_state(n, t, history)
                assert state[0] < n
                if t < BASE_HORIZON:
                    state = sweep(state)
            rows = {t: lifted_state(n, t, history) for t, _ in trade}
            check = pair_cancellation(rows, trade)
            assert check['cancels']
            lifts.append({'width': n, 'copies': q, 'tail': remainder,
                          'literal_lift_sweeps': BASE_HORIZON,
                          'literal_lift_gate_evaluations': BASE_HORIZON*(n-1),
                          'root_free_states_checked': BASE_HORIZON+1,
                          'augmented_pair_certificate': check,
                          'proved_period_lower_bound': n+435})

    fit = fit_paid_phase()
    assert fit['status'] == 'fits_paid_source'
    terms = fit.pop('terms')
    assert fit['arbitrary_source_label_interpolation']
    fit['indicator_product_encoding'] = 'i=a tests are conjoined; an empty key is the constant one'
    fit['coefficients'] = {';'.join(f'{i}={a}' for i, a in key): str(value) for key, value in terms}
    transfers = [transfer_until_failure(terms, width) for width in (32, 48, 64, 128)]
    assert all(row['status'] == 'failed' and row['first_failure_sweep'] == 437
               and row['observed_increment'] == '-1359' for row in transfers)

    # The lift proves this common first-eighteen-cell seed at time 435 for
    # every width 16q, q>=2. Two more local sweeps determine its first 16 cells.
    seed = history[435]+history[435][:2]
    first = sweep(seed)
    second = sweep(first)
    values = [evaluate_potential(terms, state) for state in (seed, first, second)]
    assert values[1]-values[0] == 1 and values[2]-values[1] == -1359
    assert first[:17] == transfers[0]['input_prefix'][:17]
    assert second[:16] == transfers[0]['output_prefix'][:16]
    cone = {'time_435_prefix': seed, 'time_436_prefix': first,
            'time_437_first_sixteen': second[:16], 'potential_values': list(map(str, values)),
            'truncated_sweeps': 2, 'truncated_gate_evaluations': 2*17,
            'uniform_scope': 'all widths 16q, q>=2; forward prefix dependence uses one extra cell per sweep'}
    clock_cases = [pair_clock_requirement(16, fit['source_period'], periods)
                   for periods in ((), (1 << 64,), (233,), (466,))]
    here = Path(__file__).resolve().parent
    names = ('pair_charge_clock.py', 'pair_charge_audit.py', 'test_pair_charge_clock.py',
             'pair_marginal_obstruction.py', 'recurrent_rotor_counting.py', 'snaperz.py')
    return {'scope': 'Prefix-aware pair-charge obstruction, with a paid higher-order interpolation control',
            'base_certificate': {'width': 16, 'literal_sweeps': 435, 'literal_gate_evaluations': 435*15,
                                 'maximum_head': max(x[0] for x in history),
                                 'positive_time_terminal_coordinates_all_zero': True},
            'trade_components': components, 'combined_trade': trade, 'combined_time_moment': 4,
            'literal_block_lifts': lifts, 'clock_requirement_controls': clock_cases,
            'paid_third_order_fit': fit, 'cross_width_failures': transfers,
            'uniform_failure_prefix_certificate': cone,
            'source_sha256': {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            'limitations': [
                'The clock theorem requires prefix-aware pair data charge and autonomous clock modules',
                'General joint encoding and data-dependent module calls remain outside the theorem',
                'The learned phase control enumerates the entire source orbit before fitting',
                'Its failure does not exclude every three-coordinate potential',
                'No efficient canonical simulator, potential constructor, or unrestricted counting lower bound is supplied']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
