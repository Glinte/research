"""Reproduce the exact finite certificates and their all-width lift controls."""

from collections import Counter
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import time

from pair_marginal_obstruction import (
    BASE_WIDTH, BOUNDED_DELTA, BOUNDED_DENOMINATOR, HORIZON, INTEGER_DELTA,
    INTEGER_TOTAL_DELTA, INTEGER_TOTAL_DENOMINATOR,
    canonical_cycle, cumulative_profile, direct_stationarity, histogram_residual,
    initial_history, lift_state, occupation_numerators,
    verify_pair_trade_by_column_types, verify_seed,
)
from snaperz import sweep


PROFILES = [('integer', INTEGER_DELTA, 1),
            ('bounded', BOUNDED_DELTA, BOUNDED_DENOMINATOR),
            ('bounded_integer_totals', INTEGER_TOTAL_DELTA, INTEGER_TOTAL_DENOMINATOR)]


def streaming_totals(width, cap=1000000):
    profiles = {name: cumulative_profile(delta, d) for name, delta, d in PROFILES}
    totals = Counter()
    root = current = (width,)+(0,)*(width-1)
    for phase in range(cap):
        t = phase-(width-1)
        totals['true_terminal'] += current[-1]
        for name, profile in profiles.items():
            removal = profile['removal_numerators'][t] if 0 <= t <= HORIZON else 0
            totals[name] += profile['denominator']-removal
            totals[name+'_terminal'] += (profile['denominator']-removal)*current[-1]
        current = sweep(current)
        if current == root:
            period = phase+1
            break
    else:
        raise TimeoutError('streamed control reached its explicit cap')
    answers, terminals = {}, {}
    for name, profile in profiles.items():
        mass = Fraction(totals[name], profile['denominator'])
        assert mass == period-profile['mass_removed']
        answers[name] = str(mass)
        terminals[name] = str(Fraction(totals[name+'_terminal'], profile['denominator']))
    assert totals['integer_terminal'] % 2 == totals['true_terminal'] % 2
    integral_terminal = Fraction(totals['bounded_integer_totals_terminal'], INTEGER_TOTAL_DENOMINATOR)
    assert integral_terminal.denominator == 1
    assert integral_terminal % 2 == totals['true_terminal'] % 2
    if width % BASE_WIDTH == 0:
        assert totals['integer_terminal'] == totals['true_terminal']
        assert totals['bounded_terminal'] == BOUNDED_DENOMINATOR*totals['true_terminal']
    return {'width': width, 'physical_period': period,
            'stationary_occupation_totals': answers,
            'true_terminal_one_count': totals['true_terminal'],
            'weighted_terminal_one_counts': terminals,
            'integer_counter_retains_terminal_parity': True,
            'rescaled_bounded_counter_retains_terminal_parity': True,
            'literal_sweeps': period, 'literal_gates': period*(width-1),
            'full_orbit_stored': False}


def audit():
    started, work = time.monotonic(), Counter()
    seed = verify_seed()
    base = initial_history(BASE_WIDTH)
    work['seed_and_base_history_sweeps'] = 466+2*HORIZON
    work['seed_and_base_history_gates'] = (466+2*HORIZON)*(BASE_WIDTH-1)
    full_cycles = []
    for n in (16, 17, 18):
        orbit = canonical_cycle(n)
        work['full_cycle_construction_sweeps'] += len(orbit)
        work['full_cycle_construction_gates'] += len(orbit)*(n-1)
        results = {}
        for name, delta, denominator in PROFILES:
            weights = occupation_numerators(orbit, delta, denominator)
            checked = direct_stationarity(orbit, weights)
            work['occupation_input_edge_verification_sweeps'] += len(orbit)
            work['occupation_input_edge_verification_gates'] += len(orbit)*(n-1)
            work['full_cycle_weighted_histogram_updates'] += checked['weighted_histogram_updates']
            profile = cumulative_profile(delta, denominator)
            mass = Fraction(sum(weights), denominator)
            assert mass == len(orbit)-profile['mass_removed']
            results[name] = {'weight_denominator': denominator, 'root_numerator': weights[0],
                             'minimum_numerator': min(weights), 'maximum_numerator': max(weights),
                             'total_mass': str(mass), 'mass_removed': str(profile['mass_removed']),
                             'weighted_terminal_one_count': str(Fraction(
                                 sum(w*x[-1] for x, w in zip(orbit, weights)), denominator)),
                             'direct_stationarity': checked}
        true_terminal = sum(x[-1] for x in orbit)
        assert Fraction(results['integer']['weighted_terminal_one_count']) % 2 == true_terminal % 2
        assert Fraction(results['bounded_integer_totals']['weighted_terminal_one_count']) % 2 == true_terminal % 2
        full_cycles.append({'width': n, 'physical_period': len(orbit),
                            'true_terminal_one_count': true_terminal, 'profiles': results})

    lift_checks = []
    for n in [32, 33, 34, 48, 49, 50, 64, 65, 66, 128, 129, 130, 1024, 1025, 1026]:
        history = initial_history(n)
        assert history == [lift_state(x, n, t) for t, x in enumerate(base)]
        assert len(set(history)) == HORIZON+1
        assert max(x[0] for x in history) < n
        checks = {}
        for name, delta, _ in PROFILES:
            checks[name] = verify_pair_trade_by_column_types(history, delta)
            work['lift_coordinate_signature_entries'] += checks[name]['coordinate_signature_entries']
            work['lift_signed_histogram_updates'] += checks[name]['signed_histogram_updates']
        work['lift_physical_sweeps'] += HORIZON
        work['lift_physical_gates'] += HORIZON*(n-1)
        lift_checks.append({'width': n, 'remainder': n % 16,
                            'literal_sweeps': HORIZON, 'literal_gates': HORIZON*(n-1),
                            'canonical_period_not_computed_for_this_check': True,
                            'pair_checks': checks})
    controls = [streaming_totals(n) for n in (32, 50)]
    assert controls[0]['physical_period'] == 6590 and controls[1]['physical_period'] == 439822
    for row in controls:
        work['independent_streaming_sweeps'] += row['literal_sweeps']
        work['independent_streaming_gates'] += row['literal_gates']

    triples = {name: [{'values': values, 'residual_numerator': value}
                     for values, value in sorted(histogram_residual(base, delta, (2, 8, 11)).items())]
               for name, delta, _ in PROFILES}
    assert triples['integer']
    directory = Path(__file__).parent
    sources = ['pair_marginal_obstruction.py', 'pair_marginal_audit.py',
               'pair_marginal_search.py', 'snaperz.py']
    return {'status': 'verified', 'seed_certificate': seed,
            'frozen_deltas': {'integer': INTEGER_DELTA, 'bounded': BOUNDED_DELTA},
            'full_canonical_cycle_checks': full_cycles, 'literal_block_lift_checks': lift_checks,
            'streamed_period_controls': controls, 'triple_coordinates': [2, 8, 11],
            'triple_residuals': triples, 'principal_work': dict(work),
            'source_sha256': {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in sources}, 'elapsed_seconds': time.monotonic()-started,
            'limitations': [
                'The theorem preserves stationarity of pair marginals, not their unknown true-orbit values.',
                'The universal widths are 16q, 16q+1, and 16q+2 for q>=1; no claim is made for other remainders.',
                'Integer weights may equal two. The bounded certificate is fractional. Neither is a Boolean-subset certificate.',
                'All measures are supported on canonical states, but their total weights do not count those states once.',
                'No optimizer output or empirical period extrapolation is used in the all-width proof.',
                'The general subexponential counting problem remains open.']}


def json_default(value):
    if isinstance(value, Fraction):
        return str(value)
    raise TypeError(type(value).__name__)


if __name__ == '__main__':
    result = audit()
    target = Path(__file__).with_name('results')/'pair-marginal-obstruction.json'
    target.write_text(json.dumps(result, indent=2, default=json_default)+'\n')
    print('Verified exact pair-marginal certificates; wrote', target, flush=True)
