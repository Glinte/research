"""Independent incoming-step, driven-block and canonical moving-cut checks."""

from collections import Counter
from dataclasses import asdict
import hashlib
import json
from pathlib import Path

from bounded_four_wave import wave_state, wave_period
from scalar_counter import _advance
from snaperz import states
from template_synthesis import prefix_color
from wave_arrival import WavePhase, drive_wave, packet_arrival_pairs, absorb_prefix
from wave_suffix_return import PacketState, LiteralTailPowers


def pair_compatible(word):
    def good(a, b):
        return (a == 0 and b % 2 == 0) or (a % 2 == b % 2 == 1)
    return any(all(good(word[j], word[j+1])
                   for j in range(offset, len(word)-1, 2))
               for offset in (0, 1))


def single_arrivals():
    rows, totals = [], Counter()
    for width in tuple(range(5, 97))+(129, 257, 503):
        accepted = rejected = gates = 0
        for phase in range(wave_period(width)):
            compact = WavePhase(width, phase)
            assert pair_compatible(compact.materialize()) == (
                width == 5 and phase in (3, 5))
            source = [1]+list(wave_state(width, phase))
            color = prefix_color(source[:3])
            _advance(source)
            gates += width
            result = compact.arrival()
            if result is None:
                rejected += 1
                assert color == prefix_color(source[:3]) == 0
            else:
                accepted += 1
                assert color == 1
                assert tuple(source) == result.materialize()
                assert source[-1] == 0
        assert accepted == width-2
        row = dict(width=width, accepted_phases=accepted, rejected_phases=rejected,
                   source_sweeps=accepted+rejected, source_gates=gates)
        rows.append(row)
        totals.update({key: value for key, value in row.items() if key != 'width'})
    return dict(widths=len(rows), totals=dict(totals), rows=rows)


def packet_phase_exclusion():
    totals = Counter()
    for m in range(1, 9):
        for k in (max(5, m+2), m+10):
            for controller in states(m+1):
                if controller[0] < 2:
                    continue
                initial = PacketState(k, controller[0]-1, controller[1:])
                source = list(initial.materialize())
                for _ in range(3*k+initial.packet-6):
                    assert not pair_compatible(source[:5])
                    _advance(source)
                    totals['source_sweeps'] += 1
                    totals['source_gates'] += len(source)-1
                totals['complete_return_intervals'] += 1
    short_states, compatible = 0, set()
    for m in (1, 2):
        for controller in states(m+1):
            if controller[0] < 2:
                continue
            initial = PacketState(4, controller[0]-1, controller[1:])
            source = list(initial.materialize())
            for _ in range(6+initial.packet):
                short_states += 1
                if pair_compatible(source):
                    compatible.add(tuple(source))
                _advance(source)
                totals['short_case_sweeps'] += 1
                totals['short_case_gates'] += len(source)-1
    expected = {wave_state(5, phase)+tail for phase in (3, 5) for tail in ((), (1,))}
    assert compatible == expected and short_states == 29
    return dict(totals, short_pair_compatible_states=sorted(compatible))


def explicit_drives():
    totals, digest = Counter(), hashlib.sha256()
    for width in range(5, 17):
        for phase in range(wave_period(width)):
            initial = WavePhase(width, phase)
            for first in range(1, 9):
                for gap in range(1, 9):
                    arrivals = (first, first+gap, first+2*gap)
                    result = drive_wave(initial, arrivals, arrivals[-1]+5)
                    source = list(initial.materialize())
                    for tick in range(1, result['elapsed']+1):
                        if tick in arrivals:
                            source.insert(0, 1)
                        assert source[-1] == 0
                        totals['validation_gates'] += len(source)-1
                        _advance(source)
                        totals['validation_sweeps'] += 1
                        assert source[-1] == 0
                    assert tuple(source) == result['endpoint'].materialize()
                    if result['status'] == 'phase_escape':
                        assert prefix_color((1, source[0], source[1])) == 0
                        assert result['elapsed']+1 == result['first_unsupported_arrival']
                    totals['cases'] += 1
                    totals[result['status']] += 1
                    totals['arrival_tests'] += result['arrival_tests']
                    totals['gap_updates'] += result['gap_updates']
                    digest.update(repr((width, phase, arrivals, result)).encode())
    return dict(**totals, case_records_sha256=digest.hexdigest())


def packet_pairs():
    totals, digest = Counter(), hashlib.sha256()
    for m in range(1, 8):
        for controller in states(m+1):
            if controller[0] < 2:
                continue
            for k in (4, m+4):
                initial = PacketState(k, controller[0]-1, controller[1:])
                for count in (1, 2, 5):
                    powers = LiteralTailPowers(100000)
                    result = packet_arrival_pairs(initial, count, powers)
                    source, visits = list(initial.materialize()), 0
                    for _ in range(count):
                        source.insert(0, 1)
                        for _ in range(2):
                            visits += source[-1]
                            totals['validation_gates'] += len(source)-1
                            _advance(source)
                            totals['validation_sweeps'] += 1
                    assert tuple(source) == result['endpoint'].materialize()
                    assert visits == result['terminal_visits']
                    totals['cases'] += 1
                    totals['nonzero_terminal_cases'] += visits > 0
                    totals['cases_outside_return_promise'] += k < initial.packet+2
                    totals['tail_construction_sweeps'] += powers.work['sweeps']
                    totals['tail_construction_gates'] += powers.work['gates']
                    digest.update(repr((initial, count, result)).encode())
    return dict(**totals, case_records_sha256=digest.hexdigest())


def compact_controls():
    q, k = 10**100+7, 10**100+19
    initial = PacketState(k, 3, (0, 0, 0, 5, 0, 0, 0, 0))
    powers = LiteralTailPowers(100000)
    result = packet_arrival_pairs(initial, q, powers)
    # Independent full suffix cycle certifies both the compact endpoint
    # and the huge integer terminal count; no physical background exists.
    root, source = initial.tail, list(initial.tail)
    orbit, prefix_counts = [], [0]
    while not orbit or tuple(source) != root:
        orbit.append(tuple(source))
        prefix_counts.append(prefix_counts[-1]+source[-1])
        _advance(source)
    laps, remainder = divmod(2*q, len(orbit))
    assert result['endpoint'] == PacketState(k+q, 3, orbit[remainder])
    assert result['terminal_visits'] == laps*prefix_counts[-1]+prefix_counts[remainder]
    wave_initial = WavePhase(17, 10)
    wave_result = wave_initial.paired_arrivals(q)
    # Separate physical controls support the all-q induction. The huge
    # wave itself is deliberately never expanded or replayed.
    validation = Counter()
    for count in (1, 2, 17, 31):
        source = list(wave_initial.materialize())
        for _ in range(count):
            source.insert(0, 1)
            for _ in range(2):
                validation['source_gates'] += len(source)-1
                _advance(source)
                validation['source_sweeps'] += 1
        assert tuple(source) == wave_initial.paired_arrivals(count).materialize()
    return dict(pair_count=q, packet_initial=asdict(initial),
                packet_endpoint=asdict(result['endpoint']),
                elapsed=result['elapsed'], terminal_visits=result['terminal_visits'],
                source_sweeps=0, suffix_construction=powers.work,
                suffix_certificate=dict(period=len(orbit), visits=prefix_counts[-1],
                                        sweeps=len(orbit), gates=len(orbit)*7),
                wave_initial=asdict(wave_initial), wave_endpoint=asdict(wave_result),
                small_wave_validation=dict(validation))


def canonical_control(n, time, cut, wave_width, wave_phase=0):
    source = [n]+[0]*(n-1)
    for _ in range(time):
        _advance(source)
    entrance = tuple(source)
    wave = WavePhase(wave_width, wave_phase)
    assert entrance[cut:cut+wave_width] == wave.materialize()
    powers = LiteralTailPowers(100000)
    result = absorb_prefix(entrance[:cut], wave, entrance[cut+wave_width:], powers=powers)
    assert result['status'] == 'phase_escape'
    visits = 0
    for _ in range(result['elapsed']):
        visits += source[-1]
        _advance(source)
    assert tuple(source) == result['prefix']+result['wave'].materialize()+result['tail']
    assert visits == result['terminal_visits']
    return dict(width=n, phase=time, cut=cut, wave_width=wave_width,
                wave_phase=wave_phase, entrance=entrance,
                status=result['status'], elapsed=result['elapsed'], terminal_visits=visits,
                accepted_arrivals=result['accepted_arrivals'],
                first_unsupported_arrival=result['first_unsupported_arrival'],
                final_prefix=result['prefix'], final_wave=asdict(result['wave']),
                final_tail=result['tail'], prefix_sweeps=result['prefix_sweeps'],
                prefix_gates=result['prefix_gates'], tail_construction=powers.work,
                membership_sweeps=time, membership_gates=time*(n-1),
                validation_sweeps=result['elapsed'], validation_gates=result['elapsed']*(n-1))


def main():
    here = Path(__file__).parent
    sources = ('wave_arrival.py', 'wave_arrival_audit.py', 'test_wave_arrival.py',
               'wave-arrival-absorption.md', 'bounded_four_wave.py', 'bounded_three.py',
               'wave_suffix_return.py', 'deletion_code_counter.py', 'sixteen_section.py',
               'template_synthesis.py', 'snaperz.py', 'scalar_counter.py')
    result = dict(scope='Exact driven identities and bounded canonical controls; no fast general counter',
                  single_arrivals=single_arrivals(), explicit_drives=explicit_drives(),
                  packet_phase_exclusion=packet_phase_exclusion(),
                  packet_pairs=packet_pairs(), compact_controls=compact_controls(),
                  canonical_controls=[canonical_control(*args) for args in
                      ((8, 13, 3, 5, 3), (8, 21, 3, 5, 5),
                       (29, 2847, 23, 5), (31, 1590, 26, 5),
                       (33, 8945, 26, 6), (35, 5944, 25, 8))],
                  preliminary_work='Exploratory root-prefix, wave-phase and canonical probes preceded this fresh audit and are excluded from its work totals.',
                  source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                                 for name in sources})
    path = here/'results'/'wave-arrival-absorption.json'
    path.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(path=str(path), single_arrivals=result['single_arrivals']['totals'],
                          packet_phase_exclusion=result['packet_phase_exclusion'],
                          explicit_drives=result['explicit_drives'], packet_pairs=result['packet_pairs'],
                          canonical_controls=[{key: x[key] for key in
                             ('width','elapsed','accepted_arrivals','first_unsupported_arrival')}
                                              for x in result['canonical_controls']]), indent=2))


if __name__ == '__main__':
    main()
