"""Independent complete excursions and charged controls for native reflection."""

from collections import Counter
from pathlib import Path
import hashlib
import json

from local_score_obstruction import sector
from native_delay_line import NativeDelayLine, FLUX
from native_reflection import NativeReflection, reflection_certificate
from scalar_counter import _advance
from sixteen_section import is_catalan


def audit_length(length, *, check_sectors=True):
    reflection = NativeReflection(length)
    work, milestones = Counter(), {}
    for time, word in reflection.milestones():
        assert word.width == word.mass == reflection.width
        value = word.materialize()
        assert is_catalan(value) and sector(value) == 0
        if time in milestones:
            assert milestones[time] == value
        milestones[time] = value
        work['milestone_output_coordinates'] += len(value)
    state = list(reflection.initial().materialize())
    work['initial_output_coordinates'] += len(state)
    visits, peak, departures = 0, max(state), []
    digest = hashlib.sha256()
    for time in range(reflection.elapsed_sweeps+1):
        if time in milestones:
            assert tuple(state) == milestones[time]
            digest.update(bytes(state))
            work['milestone_comparisons'] += 1
        assert state[-1] == 0
        peak = max(peak, max(state))
        if check_sectors:
            assert sector(state) == time % 2
            work['sector_state_checks'] += 1
        if time == reflection.elapsed_sweeps:
            break
        if time >= 24:
            prefix = state[:11]
            before = prefix[-1]
            _advance(prefix)
            outgoing = prefix[-1]-before
            work['prefix_flux_verification_gates'] += 10
            if outgoing != FLUX[(time+2) % 6]:
                departures.append((time+1, outgoing))
        visits += state[-1]
        _advance(state)
        work['scalar_source_sweeps'] += 1
        work['scalar_source_gates'] += len(state)-1
    assert departures == [(6*length-8, -6), (6*length-2, -8)]
    assert visits == 0
    assert tuple(state) == reflection.endpoint().materialize()
    return {'delay_length': length, 'width': reflection.width,
            'elapsed_sweeps': reflection.elapsed_sweeps,
            'terminal_one_visits': visits, 'maximum_observed_occupancy': peak,
            'return_packet_arrivals_and_flux': departures,
            'milestone_sha256': digest.hexdigest(), 'work': dict(work),
            'endpoint_constructor_source_sweeps': 0,
            'endpoint_output_coordinates': reflection.width}


def composed_controls():
    work = Counter()
    rows = []
    for length in (24, 30, 60):
        capacity = NativeDelayLine(length).capacity
        for rank in (1, capacity//2, capacity):
            line = NativeDelayLine(length, (rank,))
            reflection = NativeReflection(length)
            combined = reflection.from_single_deficit(rank)
            state = list(line.state_at(0))
            visits = 0
            for time in range(combined['elapsed_sweeps']):
                if time == line.first_driver_time:
                    assert tuple(state) == reflection.initial().materialize()
                visits += state[-1]
                _advance(state)
                work['scalar_source_sweeps'] += 1
                work['scalar_source_gates'] += len(state)-1
            assert tuple(state) == combined['endpoint'].materialize()
            assert visits == combined['terminal_one_visits'] == 0
            rows.append({'delay_length': length, 'initial_rank': rank,
                         'elapsed_sweeps': combined['elapsed_sweeps']})
    return {'cases': rows, 'work': dict(work)}


def symbolic_control():
    length = 6*10**100
    reflection = NativeReflection(length)
    rank = 10**100+17
    combined = reflection.from_single_deficit(rank)
    word = combined['endpoint']
    assert word.width == word.mass == 4*length+10
    assert combined['elapsed_sweeps'] == 6*(rank+length)
    indices = (0, 3, 7, 9, 10, 15, length+3, length+4,
               length+13, length+14, word.width-1)
    return {'delay_length': length, 'initial_deficit_rank': rank,
            'width': word.width, 'elapsed_sweeps': combined['elapsed_sweeps'],
            'terminal_one_visits': combined['terminal_one_visits'],
            'endpoint_blocks': word.blocks,
            'coordinate_queries': {i: word.coordinate(i) for i in indices},
            'source_sweeps': 0, 'full_state_materializations': 0,
            'scope': 'One composed transport and reflection, not a full period'}


def main():
    rows = []
    for length in range(24, 289, 6):
        row = audit_length(length)
        rows.append(row)
        print(length, row['elapsed_sweeps'], row['return_packet_arrivals_and_flux'], flush=True)
    result = {'local_certificate': reflection_certificate(), 'lengths': rows,
              'large_control': audit_length(1200, check_sectors=False),
              'composed_controls': composed_controls(),
              'symbolic_control': symbolic_control()}
    files = ('native_reflection.py', 'native_reflection_audit.py',
             'test_native_reflection.py', 'native_delay_line.py',
             'scalar_counter.py', 'snaperz.py', 'local_score_obstruction.py',
             'sixteen_section.py')
    result['source_sha256'] = {name: hashlib.sha256(Path(name).read_bytes()).hexdigest()
                               for name in files}
    Path('results/native-reflection.json').write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    main()
