"""Independent source replays and charged suffix-query controls."""

from dataclasses import asdict
import hashlib
import json
from pathlib import Path

from scalar_counter import _advance
from snaperz import states
from wave_suffix_return import (PacketState, LiteralTailPowers,
                                PowerBudgetExceeded, round_trip)


def independent_source(k, tail):
    if k == 4:
        return (3, 2, 0, 0)+tuple(tail)
    repetitions, ending = divmod(k-5, 3)
    endings = ((1, 0), (1, 1, 0), (1, 2, 0, 0))
    return (3, 2, 0)+(1, 2, 0)*repetitions+endings[ending]+tuple(tail)


def source_control(k, z):
    powers = LiteralTailPowers()
    result = round_trip(k, z, powers)
    root = independent_source(k, z)
    assert PacketState(k, 1, z).materialize() == root
    state, visits = list(root), 0
    for _ in range(result['elapsed']):
        visits += state[-1]
        _advance(state)
    assert tuple(state) == result['endpoint'].materialize()
    assert visits == result['terminal_visits']
    assert visits % 2 == result['terminal_parity']
    return dict(
        background_width=k, tail=z, elapsed=result['elapsed'],
        endpoint=asdict(result['endpoint']), terminal_visits=visits,
        tail_work=powers.work, source_sweeps=result['elapsed'],
        source_gates=result['elapsed']*(len(root)-1))


def complete_small_suffixes():
    records = []
    for k in range(4, 13):
        for m in range(1, 9):
            totals = dict(cases=0, tail_sweeps=0, tail_gates=0,
                          source_sweeps=0, source_gates=0,
                          largest_returned_packet=0, nonzero_terminal_cases=0)
            for balanced in states(m):
                z = (balanced[0]-1,)+balanced[1:]
                r = source_control(k, z)
                totals['cases'] += 1
                totals['tail_sweeps'] += r['tail_work']['sweeps']
                totals['tail_gates'] += r['tail_work']['gates']
                totals['source_sweeps'] += r['source_sweeps']
                totals['source_gates'] += r['source_gates']
                totals['largest_returned_packet'] = max(
                    totals['largest_returned_packet'], r['endpoint']['packet'])
                totals['nonzero_terminal_cases'] += int(r['terminal_visits'] > 0)
            assert totals['largest_returned_packet'] == m
            records.append(dict(background_width=k, suffix_width=m, **totals))
    return records


def independent_power(root, duration):
    if not root:
        return (), 0, dict(sweeps=0, gates=0)
    orbit, bits, state = [], [], list(root)
    while not orbit or tuple(state) != root:
        orbit.append(tuple(state))
        bits.append(state[-1])
        _advance(state)
    laps, residual = divmod(duration, len(orbit))
    return (orbit[residual], laps*sum(bits)+sum(bits[:residual]),
            dict(sweeps=len(orbit), gates=len(orbit)*(len(root)-1)))


def compact_control():
    k, z = 10**100+7, (1, 2, 0, 1, 0, 1, 1, 1)
    powers = LiteralTailPowers()
    result = round_trip(k, z, powers)
    y, first, work1 = independent_power(z, k-3)
    w, second, work2 = independent_power(y[1:], 2*k-2)
    assert result['endpoint'] == PacketState(k, 1+y[0], (0,)+w)
    assert result['terminal_visits'] == first+second
    return dict(
        background_width=k, tail=z, endpoint=asdict(result['endpoint']),
        elapsed=result['elapsed'], terminal_visits=result['terminal_visits'],
        terminal_parity=result['terminal_parity'], tail_work=powers.work,
        independent_suffix_sweeps=work1['sweeps']+work2['sweeps'],
        independent_suffix_gates=work1['gates']+work2['gates'],
        source_materialized=False, full_source_replayed=False,
        verification='Independent short powers plus the proved symbolic interaction identity.')


def failed_doubling_controls():
    records = []
    for k in (4, 5):
        for ones in range(4):
            root = independent_source(k, (1,)*ones+(0,))
            state, period, cap, visits = list(root), 0, 0, 0
            while period == 0 or tuple(state) != root:
                cap = max(cap, max(state))
                visits += state[-1]
                _advance(state)
                period += 1
            records.append(dict(background_width=k, appended_ones=ones,
                                period=period, maximum_occupancy=cap,
                                terminal_visits=visits, gates=period*(len(root)-1)))
    assert [r['period'] for r in records if r['background_width'] == 4] == [7, 15, 31, 33]
    return records


def audit():
    small = complete_small_suffixes()
    large = [source_control(1000, z) for z in (
        (2, 1, 0, 1, 2, 0, 1, 0), (1, 1, 2, 0, 1, 2, 0, 0),
        (1, 2, 0, 1, 0, 1, 1, 1))]
    compact = compact_control()
    doubling = failed_doubling_controls()
    powers = LiteralTailPowers(1)
    try:
        round_trip(1000, (1, 0, 1), powers)
    except PowerBudgetExceeded:
        budget = dict(status='budget_exhausted', endpoint_returned=False, work=powers.work)
    else:
        raise AssertionError('budget exhaustion was not reported')
    here = Path(__file__).resolve().parent
    sources = ('wave_suffix_return.py', 'wave_suffix_return_audit.py',
               'test_wave_suffix_return.py', 'bounded_three.py',
               'snaperz.py', 'scalar_counter.py')
    return dict(
        complete_small_suffix_controls=small, explicit_large_controls=large,
        compact_control=compact, failed_doubling_controls=doubling,
        budget_control=budget,
        fresh_work=dict(
            source_cases=sum(r['cases'] for r in small)+len(large),
            tail_sweeps=sum(r['tail_sweeps'] for r in small)
                        +sum(r['tail_work']['sweeps'] for r in large)
                        +compact['tail_work']['sweeps']+powers.work['sweeps'],
            tail_gates=sum(r['tail_gates'] for r in small)
                       +sum(r['tail_work']['gates'] for r in large)
                       +compact['tail_work']['gates']+powers.work['gates'],
            source_sweeps=sum(r['source_sweeps'] for r in small)+sum(r['source_sweeps'] for r in large),
            source_gates=sum(r['source_gates'] for r in small)+sum(r['source_gates'] for r in large),
            compact_independent_suffix_sweeps=compact['independent_suffix_sweeps'],
            compact_independent_suffix_gates=compact['independent_suffix_gates'],
            doubling_probe_sweeps=sum(r['period'] for r in doubling),
            doubling_probe_gates=sum(r['gates'] for r in doubling)),
        source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                       for name in sources},
        scope=[
            'The clock is one packet round trip, not a full-state return period.',
            'Both shorter queries and all cycle discovery are charged.',
            'The compact astronomical source is not materialized or independently replayed.',
            'The returned packet is unrestricted; recursive closure is still missing.',
            'These initial prefixes are color one and noncanonical.',
            'Preliminary suffix probes, 7500 exploratory checks and unit tests are outside fresh_work.',
            'No canonical period or subexponential canonical counting algorithm is computed.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
