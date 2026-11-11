"""Complete finite controller domains, source cycles and affine-width controls."""

from collections import Counter
from dataclasses import asdict
import hashlib
import json
from math import comb, lcm
from pathlib import Path

from bounded_three import shield_block
from packet_return_counter import packet_return, count_packet_cycle, controller_size
from scalar_counter import _advance
from snaperz import states
from wave_suffix_return import PacketState, LiteralTailPowers


def independent_source(initial):
    k, h = initial.background_width, initial.packet
    if k == 4:
        return (h+2, 2, 0, 0)+initial.tail
    copies, ending = divmod(k-5, 3)
    ends = ((1, 0), (1, 1, 0), (1, 2, 0, 0))
    return (h+2, 2, 0)+(1, 2, 0)*copies+ends[ending]+initial.tail


def replay_cycle(initial, result, expected_sections=None):
    assert result['status'] == 'complete'
    root = independent_source(initial)
    assert root == initial.materialize()
    state, visits = list(root), 0
    base = shield_block(initial.background_width)
    for t in range(result['period']):
        if expected_sections is not None:
            k = initial.background_width
            in_section = state[0] >= 3 and tuple(state[1:k]) == base[1:]
            assert in_section == (t in expected_sections)
            if in_section:
                assert (state[0]-2, tuple(state[k:])) == expected_sections[t]
        visits += state[-1]
        _advance(state)
        assert (tuple(state) == root) == (t+1 == result['period'])
    assert visits == result['terminal_visits']
    assert visits % 2 == result['terminal_parity']
    return dict(source_sweeps=result['period'],
                source_gates=result['period']*(len(root)-1))


def complete_controller_domain(k, m):
    seen, periods, returns = set(), Counter(), Counter()
    map_powers = LiteralTailPowers(10000000)
    totals = dict(cycles=0, counter_tail_sweeps=0, counter_tail_gates=0,
                  source_sweeps=0, source_gates=0)
    digest, longest = hashlib.sha256(), None
    for word in states(m+1):
        if word[0] < 2:
            continue
        initial = PacketState(k, word[0]-1, word[1:])
        if initial in seen:
            continue
        state, clock, visits = initial, 0, 0
        sections = {}
        while state not in seen:
            seen.add(state)
            sections[clock] = (state.packet, state.tail)
            block = packet_return(state, map_powers)
            clock += block['elapsed']
            visits += block['terminal_visits']
            state = block['endpoint']
        assert state == initial
        result = count_packet_cycle(initial)
        assert result['period'] == clock and result['terminal_visits'] == visits
        assert result['returns'] == len(sections)
        validation = replay_cycle(initial, result, sections)
        totals['cycles'] += 1
        totals['counter_tail_sweeps'] += result['tail_work']['sweeps']
        totals['counter_tail_gates'] += result['tail_work']['gates']
        for key, value in validation.items():
            totals[key] += value
        periods[result['period']] += 1
        returns[result['returns']] += 1
        record = dict(initial=asdict(initial), period=clock, terminal_visits=visits,
                      returns=len(sections))
        digest.update(json.dumps(record, sort_keys=True).encode())
        if longest is None or clock > longest['period']:
            longest = record
    assert len(seen) == controller_size(m)
    return dict(background_width=k, suffix_width=m,
                controller_states=len(seen), **totals,
                map_construction=map_powers.work,
                period_histogram=dict(sorted(periods.items())),
                return_count_histogram=dict(sorted(returns.items())),
                longest_cycle=longest, cycle_records_sha256=digest.hexdigest())


def compositions(width, mass):
    if width == 1:
        yield (mass,)
        return
    for head in range(mass+1):
        for tail in compositions(width-1, mass-head):
            yield (head,)+tail


def suffix_order_certificate(m):
    seen, periods, order = set(), Counter(), 1
    for mass in range(m):
        for root in compositions(m, mass):
            if root in seen:
                continue
            state, period = list(root), 0
            while tuple(state) not in seen:
                seen.add(tuple(state))
                _advance(state)
                period += 1
            assert tuple(state) == root
            periods[period] += 1
            order = lcm(order, period)
    assert len(seen) == comb(2*m-1, m)
    return dict(suffix_width=m, composition_states=len(seen), order=order,
                cycle_counts=dict(sorted(periods.items())),
                sweeps=len(seen), gates=len(seen)*(m-1))


def compact_affine_control(order_certificate):
    m, modulus, k = 5, order_certificate['order'], 10**100+7
    assert modulus == 60
    residue = k % modulus
    while residue < m+2:
        residue += modulus
    h, tail = 1, (1, 0, 1, 1, 1)
    low = PacketState(residue, h, tail)
    high = PacketState(residue+modulus, h, tail)
    huge = PacketState(k, h, tail)
    r0, r1, actual = (count_packet_cycle(x) for x in (low, high, huge))
    checks = [replay_cycle(low, r0), replay_cycle(high, r1)]
    laps = (k-residue)//modulus
    assert actual['returns'] == r0['returns'] == r1['returns']
    assert r1['period']-r0['period'] == 3*modulus*r0['returns']
    assert actual['period'] == r0['period']+laps*(r1['period']-r0['period'])
    assert actual['terminal_visits'] == r0['terminal_visits']+laps*(
        r1['terminal_visits']-r0['terminal_visits'])
    assert actual['period'] == 30*k-45
    assert actual['terminal_visits'] == 12*k-18
    return dict(
        initial=asdict(huge), result=actual, modulus=modulus,
        small_backgrounds=(residue, residue+modulus), small_results=(r0, r1),
        independent_small_source_sweeps=sum(c['source_sweeps'] for c in checks),
        independent_small_source_gates=sum(c['source_gates'] for c in checks),
        full_astronomical_source_materialized=False,
        verification='Exact suffix-order certificate and affine-width theorem, with two complete small source replays.')


def audit():
    domains = [complete_controller_domain(max(4, m+2)+offset, m)
               for m in range(1, 9) for offset in (0, 1, 5)]
    orders = [suffix_order_certificate(m) for m in range(1, 9)]
    compact = compact_affine_control(orders[4])
    initial = PacketState(8, 1, (1, 0))
    budgets = [count_packet_cycle(initial, max_returns=1),
               count_packet_cycle(initial, max_tail_sweeps=0)]
    assert all(r['period'] is None and r['terminal_visits'] is None for r in budgets)
    here = Path(__file__).resolve().parent
    sources = ('packet_return_counter.py', 'packet_return_counter_audit.py',
               'test_packet_return_counter.py', 'wave_suffix_return.py',
               'bounded_three.py', 'snaperz.py', 'scalar_counter.py')
    return dict(
        complete_controller_domains=domains, suffix_order_certificates=orders,
        compact_affine_control=compact, budget_controls=budgets,
        fresh_work=dict(
            controller_states=sum(r['controller_states'] for r in domains),
            complete_source_cycles=sum(r['cycles'] for r in domains),
            map_tail_sweeps=sum(r['map_construction']['sweeps'] for r in domains),
            map_tail_gates=sum(r['map_construction']['gates'] for r in domains),
            counter_tail_sweeps=sum(r['counter_tail_sweeps'] for r in domains),
            counter_tail_gates=sum(r['counter_tail_gates'] for r in domains),
            source_sweeps=sum(r['source_sweeps'] for r in domains),
            source_gates=sum(r['source_gates'] for r in domains),
            order_certificate_sweeps=sum(r['sweeps'] for r in orders),
            order_certificate_gates=sum(r['gates'] for r in orders),
            compact_control_tail_sweeps=sum(r['tail_work']['sweeps'] for r in compact['small_results'])
                                        +compact['result']['tail_work']['sweeps'],
            compact_control_tail_gates=sum(r['tail_work']['gates'] for r in compact['small_results'])
                                       +compact['result']['tail_work']['gates'],
            compact_small_source_sweeps=compact['independent_small_source_sweeps'],
            compact_small_source_gates=compact['independent_small_source_gates'],
            budget_tail_sweeps=sum(r['tail_work']['sweeps'] for r in budgets),
            budget_tail_gates=sum(r['tail_work']['gates'] for r in budgets)),
        source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                       for name in sources},
        scope=[
            'Every physical cycle meeting each listed controller domain is replayed once.',
            'All intermediate source phases are checked for premature section returns.',
            'The complete counter and separate map construction both have their suffix work charged.',
            'The astronomical source is not materialized; its result has an affine-width certificate.',
            'Exploratory packet checks, 7145 preliminary return checks, and unit tests are outside fresh_work.',
            'The counter applies to a promised color-one family, not canonical roots.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
