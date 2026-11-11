"""Uniform nonminimal inverse-return labels, with explicit construction caps.

The conditioning predicate is exact. Expected work is linear in width,
including rejected proposals; this is not a canonical-phase distribution.
"""

import argparse
from collections import Counter
from fractions import Fraction
import json
import random

from inverse_silence_counting import easy_fibre_clock
from section_return_sampling import clock_bound, sample_source, section_return
from terminal_boltzmann import PolynomialLimit, compile_polynomials


def parameters(width, proposal_cap=None, sweep_cap=None):
    if type(width) is not int or width < 5:
        raise ValueError('integer width at least five required')
    for cap in (proposal_cap, sweep_cap):
        if cap is not None and (type(cap) is not int or cap < 0):
            raise ValueError('caps must be nonnegative integers or None')


def classify(source, work=None):
    """Certify a minimum clock or its strict failure; no hard clock is computed."""
    source = tuple(source)
    if not source or source[-1] != 1:
        raise ValueError('nonempty terminal-one Catalan state required')
    if work is None:
        work = Counter()
    mass = 0
    for i, value in enumerate(source, 1):
        if type(value) is not int or value < 0:
            raise ValueError('nonnegative integer coordinates required')
        mass += value
        work['filter_validated_coordinates'] += 1
        if mass < i:
            raise ValueError('Catalan prefix inequality failed')
    if mass != len(source):
        raise ValueError('mass must equal width')
    clock, cost = easy_fibre_clock(source)
    work['filter_inverse_sweeps'] += cost['inverse_sweeps']
    work['filter_inverse_gates'] += cost['inverse_gates']
    # Charge the trailing scan and the copied prefix, including early exits.
    work['filter_scan_and_copy_coordinates'] += len(source)
    run = cost['trailing_ones']
    minimum = 1 if run == 1 else 2 * run - 2
    result = dict(exceptional=clock is None, trailing_ones=run,
                  minimum_clock=minimum)
    if clock is None:
        result['prefix_first_one_time'] = cost['inverse_sweeps']
        result['clock_lower_bound'] = minimum + 1
    return result


def bounds(width, proposal_cap=None, sweep_cap=None):
    parameters(width, proposal_cap, sweep_cap)
    proposals = clock_bound(width - 3, 2)
    clock = clock_bound(width, 5)
    result = dict(expected_proposals_upper_bound=proposals,
                  expected_clock_upper_bound=clock)
    if proposal_cap is not None:
        result['selection_failure_probability_bound'] = (1 - 1 / proposals) ** proposal_cap
    if sweep_cap is not None:
        result['conditional_censor_probability_bound'] = min(Fraction(1), clock / (sweep_cap + 1))
    return result


def bound_report(width, proposal_cap=None, sweep_cap=None):
    """Exact compact text; do not expand a large rational to the proposal cap."""
    parameters(width, proposal_cap, sweep_cap)
    values = bounds(width, sweep_cap=sweep_cap)
    result = {key: str(value) for key, value in values.items()}
    if proposal_cap is not None:
        base = 1 - 1 / values['expected_proposals_upper_bound']
        result['selection_failure_probability_bound'] = f'({base})^{proposal_cap}'
    return result


def sample_exception(width, rng, *, proposal_cap=1000, sweep_cap=10000, work=None):
    """Uniform on nonminimal targets, conditional on finding a source before cap.

    A return cap retains that source as a censored record. Selection failure
    supplies no source or label. None caps give the theoretical exact sampler.
    """
    parameters(width, proposal_cap, sweep_cap)
    if work is None:
        work = Counter()
    attempts = 0
    while proposal_cap is None or attempts < proposal_cap:
        source = sample_source(width, rng, min_ones=3, work=work)
        attempts += 1
        work['proposals'] += 1
        certificate = classify(source, work)
        if not certificate['exceptional']:
            work['minimum_clock_rejections'] += 1
            continue
        work['accepted_sources'] += 1
        record = section_return(source, direction='inverse', sweep_cap=sweep_cap, work=work)
        if record['status'] == 'censored':
            record['clock_lower_bound'] = max(record['clock_lower_bound'],
                                             certificate['clock_lower_bound'])
        record.update(proposals=attempts, filter_certificate=certificate)
        return record
    work['selection_limits'] += 1
    return dict(status='selection_limit', proposals=attempts)


def density_interval(horizon=10, *, max_frontiers=200000, max_gates=2000000):
    """Certified interval for lim |H_n|/C_(n-1), using finite zero windows.

    The existing frontier constructor is still exponential in horizon.
    Caps are shared across all polynomial constructions in this query.
    """
    if type(horizon) is not int or horizon < 1:
        raise ValueError('positive integer horizon required')
    for cap in (max_frontiers, max_gates):
        if type(cap) is not int or cap < 1:
            raise ValueError('positive integer construction caps required')
    work, rows, total = Counter(), [], Fraction()

    def charge(cost):
        for key, value in cost.items():
            if key == 'peak_live_frontier_cells':
                work[key] = max(work[key], value)
            else:
                work[key] += value

    for k in range(1, horizon + 1):
        remaining_frontiers = max_frontiers - work['frontier_attempts']
        remaining_gates = max_gates - work['frontier_gates']
        if min(remaining_frontiers, remaining_gates) <= 0:
            raise PolynomialLimit('density construction cap exhausted', work)
        try:
            data = compile_polynomials(k, target='0' * k,
                                       max_frontiers=remaining_frontiers, max_gates=remaining_gates)
        except PolynomialLimit as error:
            charge(error.work)
            raise PolynomialLimit(str(error), work) from error
        charge(data.work)
        probability = data.probability('0' * k)
        total += probability / 4 ** k
        rows.append(dict(horizon=k, polynomial=data.polynomial('0' * k),
                         probability=probability))
    upper = Fraction(1, 4) - total
    lower = max(Fraction(1, 256), upper - Fraction(1, 4 ** (horizon + 1)))
    return dict(lower=lower, upper=upper, rows=rows, work=dict(work))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, required=True)
    parser.add_argument('--samples', type=int, default=1)
    parser.add_argument('--proposal-cap', type=int, default=1000)
    parser.add_argument('--sweep-cap', type=int, default=10000)
    parser.add_argument('--seed', type=int, default=0)
    args = parser.parse_args()
    parameters(args.width, args.proposal_cap, args.sweep_cap)
    if args.samples < 1:
        parser.error('positive sample count required')
    work, rng = Counter(), random.Random(args.seed)
    for index in range(args.samples):
        print(json.dumps(dict(index=index, **sample_exception(
            args.width, rng, proposal_cap=args.proposal_cap,
            sweep_cap=args.sweep_cap, work=work)), sort_keys=True))
    print(json.dumps(dict(kind='summary', width=args.width, work=dict(work),
                          bounds=bound_report(args.width, args.proposal_cap, args.sweep_cap)), sort_keys=True))
