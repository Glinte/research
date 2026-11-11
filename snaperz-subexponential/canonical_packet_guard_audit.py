"""Charge a bounded canonical coverage scan and independent return checks."""

from collections import Counter
from dataclasses import asdict
import hashlib
import json
from pathlib import Path

from bounded_three import shield_block
from canonical_packet_guard import packet_suffixes, guarded_return
from inert_cut_clocks import first_interaction
from local_score_obstruction import sector
from scalar_counter import _advance
from snaperz import states
from wave_suffix_return import PacketState, LiteralTailPowers


def validate_block(prefix, packet, result):
    """Use the separate in-place reference and check the first failed cut."""
    right = list(packet.materialize())
    left = list(prefix)
    source = left+right
    steps = result['elapsed'] or result['first_interaction']
    visits = 0
    for time in range(1, steps+1):
        visits += source[-1]
        _advance(source)
        _advance(left)
        _advance(right)
        independent = result['status'] == 'complete' or time < steps
        assert (source == left+right) == independent
    if result['status'] == 'complete':
        assert tuple(source) == result['endpoint']
        assert visits == result['terminal_visits']
        assert visits % 2 == result['terminal_parity']
    return dict(full_validation_sweeps=steps,
                full_validation_gates=steps*(len(source)-1),
                factor_validation_sweeps=2*steps,
                factor_validation_gates=steps*(len(source)-2))


def canonical_scan(n):
    source = [n]+[0]*(n-1)
    phase, counts, intervals = 0, Counter(), []
    powers = LiteralTailPowers(1000000)
    digest, first_safe, largest_safe = hashlib.sha256(), None, None
    while True:
        x = tuple(source)
        counts['recognizer_calls'] += 1
        # Worst-case coordinate order: validation and cuts, then at most
        # n^2 background constructions/comparisons, each O(n). This is
        # not an operation-exact timing claim for the coordinate scanner.
        counts['recognizer_cubic_size_sum'] += n**3+n
        for cut, packet in packet_suffixes(x):
            counts['packet_candidates'] += 1
            result = guarded_return(x[:cut], packet, powers)
            counts['prefix_sweeps'] += result['prefix_sweeps']
            counts['prefix_gates'] += result['prefix_gates']
            counts.update(validate_block(x[:cut], packet, result))
            record = dict(phase=phase, cut=cut, packet=asdict(packet),
                          status=result['status'], duration=result['candidate_duration'],
                          first_interaction=result['first_interaction'])
            if result['status'] == 'complete':
                counts['safe_returns'] += 1
                counts['safe_time_with_multiplicity'] += result['elapsed']
                counts['safe_prefix_sweeps'] += result['prefix_sweeps']
                counts['safe_mass_changes'] += (
                    packet.packet != result['packet_endpoint'].packet)
                counts['safe_nonzero_terminal_counts'] += result['terminal_visits'] > 0
                intervals.append((phase, phase+result['elapsed']))
                record.update(terminal_visits=result['terminal_visits'],
                              packet_endpoint=asdict(result['packet_endpoint']))
                if first_safe is None:
                    first_safe = record
                if largest_safe is None or record['duration'] > largest_safe['duration']:
                    largest_safe = record
            else:
                counts['rejected_returns'] += 1
            digest.update(json.dumps(record, sort_keys=True).encode())
        _advance(source)
        phase += 1
        if source[0] == n:
            break
    covered, end = 0, 0
    for begin, stop in sorted(intervals):
        # A balanced proper suffix retains positive mass during a safe
        # interval, so such an interval cannot contain the whole root.
        assert stop < phase
        covered += max(0, stop-max(begin, end))
        end = max(end, stop)
    if n % 2 == 0:
        assert not counts['packet_candidates']
    return dict(width=n, period=phase, canonical_discovery_sweeps=phase,
                canonical_discovery_gates=phase*(n-1), counts=dict(counts),
                suffix_construction=dict(powers.work), covered_sweep_positions=covered,
                first_safe=first_safe, largest_safe=largest_safe,
                candidate_records_sha256=digest.hexdigest())


def sector_audit():
    inputs, selected = 0, 0
    for n in range(2, 13, 2):
        for x in states(n):
            inputs += 1
            if sector(x) not in (0, 1):
                continue
            selected += 1
            assert not any(x[j] > 0 and x[j] % 2 == 0 and x[j-1] > 0
                           for j in range(1, n))
            assert not list(packet_suffixes(x))
    return dict(catalan_inputs=inputs, sector_states=selected, source_sweeps=0)


def consecutive_control(n, time, cut, k):
    source = [n]+[0]*(n-1)
    for _ in range(time):
        _advance(source)
    entrance = tuple(source)
    packet = PacketState(k, source[cut]-2, tuple(source[cut+k:]))
    assert packet.materialize() == tuple(source[cut:])
    guard = first_interaction(entrance, cut)
    assert guard['first_interaction'] is not None
    powers = LiteralTailPowers(1000000)
    prefix = entrance[:cut]
    elapsed, visits, returns, work = 0, 0, 0, Counter()
    while True:
        result = guarded_return(prefix, packet, powers)
        work['prefix_sweeps'] += result['prefix_sweeps']
        work['prefix_gates'] += result['prefix_gates']
        if result['status'] != 'complete':
            assert elapsed+result['first_interaction'] == guard['first_interaction']
            break
        elapsed += result['elapsed']
        visits += result['terminal_visits']
        returns += 1
        prefix, packet = result['endpoint'][:cut], result['packet_endpoint']
    reference_visits = 0
    for _ in range(elapsed):
        reference_visits += source[-1]
        _advance(source)
    assert tuple(source) == prefix+packet.materialize()
    assert visits == reference_visits
    return dict(width=n, phase=time, cut=cut, background_width=k, entrance=entrance,
                canonical_membership_sweeps=time, canonical_membership_gates=time*(n-1),
                first_interaction=guard['first_interaction'],
                independent_guard_discovery=guard,
                complete_returns=returns, elapsed=elapsed, terminal_visits=visits,
                constructor_prefix_work=dict(work), suffix_construction=powers.work,
                validation_sweeps=elapsed, validation_gates=elapsed*(n-1))


def arbitrary_phase_control():
    # A phase of U_5 really occurs in an even canonical state. It cannot
    # remain independent until its next packet-section visit.
    n, time, cut = 8, 13, 3
    source = [n]+[0]*(n-1)
    for _ in range(time):
        _advance(source)
    entrance = tuple(source)
    assert entrance[cut:] == (3, 0, 2, 0, 0)
    right = list(entrance[cut:])
    until_section = 0
    base = shield_block(4)
    while not (right[0] >= 3 and tuple(right[1:4]) == base[1:]):
        _advance(right)
        until_section += 1
    guard = first_interaction(entrance, cut)
    assert guard['first_interaction'] <= until_section
    return dict(width=n, phase=time, cut=cut, entrance=entrance,
                next_isolated_section=until_section,
                guard=guard, membership_sweeps=time,
                membership_gates=time*(n-1), suffix_discovery_sweeps=until_section,
                suffix_discovery_gates=until_section*(n-cut-1))


def main():
    scans = [canonical_scan(n) for n in range(6, 36)]
    totals = Counter()
    for scan in scans:
        for key in ('canonical_discovery_sweeps', 'canonical_discovery_gates',
                    'covered_sweep_positions'):
            totals[key] += scan[key]
        totals.update(scan['counts'])
        for key, value in scan['suffix_construction'].items():
            if key != 'peak_saved_states':
                totals['suffix_'+key] += value
    sources = ('canonical_packet_guard.py', 'canonical_packet_guard_audit.py',
               'test_canonical_packet_guard.py', 'canonical-packet-coverage.md',
               'packet_return_counter.py', 'wave_suffix_return.py',
               'bounded_three.py', 'inert_cut_clocks.py', 'local_score_obstruction.py',
               'sixteen_section.py', 'snaperz.py', 'scalar_counter.py')
    here = Path(__file__).parent
    out = dict(scope='Bounded applicability audit; no fast canonical counter',
               canonical_scans=scans, scan_totals=dict(totals),
               sector_exclusion=sector_audit(),
               arbitrary_phase_control=arbitrary_phase_control(),
               consecutive_controls=[consecutive_control(*args) for args in
                   ((29, 2847, 23, 4), (31, 1590, 26, 4),
                    (33, 8945, 26, 5), (35, 5944, 25, 7))],
               preliminary_work='Exploratory canonical and prefix scans preceded this fresh audit; their cost is not included in its totals.',
               source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                              for name in sources})
    path = here/'results'/'canonical-packet-coverage.json'
    path.write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps(dict(path=str(path), scan_totals=dict(totals),
                         sector_exclusion=out['sector_exclusion']), indent=2))


if __name__ == '__main__':
    main()
