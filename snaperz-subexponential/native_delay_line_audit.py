"""Local certificates and independent scalar replay of native deficit transport."""

from collections import Counter
from pathlib import Path
import hashlib
import json

from local_score_obstruction import sector
from native_delay_line import NativeDelayLine, DRIVER, RECEIVER, FLUX
from scalar_counter import _advance
from section_prefix_recognizer import prefix_certificate, verify_prefix_certificate
from sixteen_section import is_catalan


def local_certificate():
    work = Counter()
    for phase in range(6):
        # Driver may touch a delay cell or the receiver directly.
        for neighbor in (4+FLUX[(phase-1) % 6], RECEIVER[phase][0]):
            state = list(DRIVER[phase]) + [neighbor]
            _advance(state)
            assert tuple(state[:4]) == DRIVER[(phase+1) % 6]
            assert state[4]-neighbor == FLUX[phase]
            work['driver_phase_checks'] += 1
            work['driver_verification_gates'] += 4
        state = list(RECEIVER[phase]) + [0]
        state[0] += FLUX[phase]
        assert state[0] >= 0
        _advance(state)
        assert tuple(state[:4]) == RECEIVER[(phase+1) % 6]
        assert state[-1] == 0
        work['receiver_phase_checks'] += 1
        work['receiver_verification_gates'] += 4

    # All allowed neighboring binary decorations of the six local phases.
    for phase in range(6):
        left, right = 4+FLUX[phase], 4+FLUX[(phase-1) % 6]
        for d in range(2 if left else 1):
            for e in range(2 if right else 1):
                incoming = FLUX[(phase+1) % 6] + (2*d if left == 4 else 0)
                state = [left-2*d+incoming, right-2*e]
                assert min(state) >= 0
                _advance(state)
                if left == 5:
                    expected = [4+FLUX[(phase+1) % 6]-2*d, right-2*e+1]
                elif left == 4:
                    expected = [0, right-2*e]
                else:
                    expected = [5-2*e, 0]
                assert state == expected
                work['decorated_local_gate_checks'] += 1

    # Every spatial residue, temporal phase and end alignment. Repeating
    # a six-cell bulk block preserves alignment and adds positive surplus.
    for length in range(6, 12):
        line = NativeDelayLine(length)
        for phase in range(6):
            state = line.state_at(phase)
            assert sum(state) == len(state)
            assert is_catalan(state) and sector(state) == phase % 2
            work['alignment_and_mass_residue_checks'] += 1
    return dict(work)


def canonical_exclusion():
    record = prefix_certificate()
    verify_prefix_certificate(record)
    prefix = (1, 1, 3, 5)
    assert not any(tuple(row[:4]) == prefix for row in record['autonomous_prefixes'])
    for row in record['affine_response'][:30]:
        required, possible = None, True
        for (slope, intercept), target in zip(row, prefix):
            if slope == 0:
                possible &= intercept == target
            elif (target-intercept) % slope:
                possible = False
            else:
                value = (target-intercept) // slope
                possible &= value >= 1 and (required is None or required == value)
                required = value
        assert not possible
    assert prefix[1:] != (1, 1, 1)
    return {'prefix': prefix, 'autonomous_patterns_excluded': 436,
            'affine_positive_parameter_patterns_excluded': 30,
            'drain_excluded': True, 'minimum_width_with_deficits': 18,
            'criterion_minimum_width': 17,
            'queried_width_canonical_orbits_traversed': 0}


def audit_patterns(max_length=18):
    rows = []
    for length in range(2, max_length+1):
        work, digest = Counter(), hashlib.sha256()
        capacity = NativeDelayLine(length).capacity
        for bits in range(1, 1 << capacity):
            ranks = tuple(a+1 for a in range(capacity) if bits >> a & 1)
            line = NativeDelayLine(length, ranks)
            state = list(line.state_at(0))
            assert is_catalan(state)
            work['constructor_output_coordinates'] += len(state)
            visits = 0
            for time in range(line.first_driver_time+1):
                predicted = line.state_at(time)
                assert tuple(state) == predicted
                assert max(state) <= 5 and sector(state) == time % 2
                assert state[-1] == 0
                work['compared_states'] += 1
                work['constructor_output_coordinates'] += len(predicted)
                if time < line.first_driver_time:
                    visits += state[-1]
                    _advance(state)
                    work['scalar_transport_sweeps'] += 1
                    work['scalar_transport_gates'] += len(state)-1
            assert visits == line.terminal_visits(line.first_driver_time)
            assert state[:4] == [1, 1, 3, 3]
            digest.update(bytes(state))
            # Check the first branching collision, beyond the power API.
            adjacent = len(ranks) > 1 and ranks[1] == ranks[0]+1
            for offset in range(1, 5):
                _advance(state)
                work['scalar_collision_sweeps'] += 1
                work['scalar_collision_gates'] += len(state)-1
                if offset < 4:
                    assert max(state) <= 5
            assert state[3] == (4 if adjacent else 6)
            assert (max(state) > 5) == (not adjacent)
            work['adjacent_collision_cases' if adjacent else 'escape_collision_cases'] += 1
            work['patterns'] += 1
        rows.append({'delay_length': length, 'positive_sites': capacity,
                     'endpoint_sha256': digest.hexdigest(), 'work': dict(work)})
        print(length, work['patterns'], work['scalar_transport_sweeps'], flush=True)
    return rows


def long_controls(length=1000):
    capacity = NativeDelayLine(length).capacity
    line = NativeDelayLine(length, (capacity,))
    time = line.first_driver_time
    samples = set(range(7)) | {time//2, time-1, time}
    state = list(line.state_at(0))
    work = Counter(constructor_output_coordinates=len(state))
    for tick in range(time+1):
        if tick in samples:
            predicted = line.state_at(tick)
            assert tuple(state) == predicted
            work['constructor_output_coordinates'] += len(predicted)
            work['sampled_endpoint_comparisons'] += 1
        assert max(state) <= 5 and state[-1] == 0
        if tick < time:
            _advance(state)
            work['scalar_verification_sweeps'] += 1
            work['scalar_verification_gates'] += len(state)-1
    endpoint_hash = hashlib.sha256(bytes(state)).hexdigest()
    for offset in range(1, 5):
        _advance(state)
        work['scalar_verification_sweeps'] += 1
        work['scalar_verification_gates'] += len(state)-1
        assert (max(state) > 5) == (offset == 4)

    huge = 10**100+37
    capacity = NativeDelayLine(huge).capacity
    symbolic = NativeDelayLine(huge, (capacity-2, capacity))
    clock = symbolic.first_driver_time
    indices = (0, 3, 4, 5, 6, 7, huge+3, huge+4, huge+7, symbolic.width-1)
    queries = {i: symbolic.coordinate(clock, i) for i in indices}
    assert queries[3] == 3 and queries[6] == 3 and queries[symbolic.width-1] == 0
    return {'explicit': {'delay_length': length, 'width': line.width,
                         'transport_sweeps': time, 'terminal_one_visits': 0,
                         'first_cap_five_escape': time+4,
                         'single_endpoint_output_coordinates': line.width,
                         'literal_transport_gates': time*(line.width-1),
                         'endpoint_sha256': endpoint_hash, 'work': dict(work)},
            'symbolic': {'delay_length': huge, 'width': symbolic.width,
                         'supplied_deficit_ranks': symbolic.deficits,
                         'summary': symbolic.transport_summary(),
                         'endpoint_coordinate_queries': queries,
                         'constructor_source_sweeps': 0,
                         'full_state_materializations': 0,
                         'scope': 'Transport to first driver collision only'}}


def main():
    result = {'local_certificate': local_certificate(),
              'canonical_exclusion': canonical_exclusion(),
              'patterns': audit_patterns(), 'controls': long_controls()}
    files = ('native_delay_line.py', 'native_delay_line_audit.py',
             'test_native_delay_line.py', 'scalar_counter.py', 'snaperz.py',
             'local_score_obstruction.py', 'sixteen_section.py',
             'section_prefix_recognizer.py')
    result['source_sha256'] = {name: hashlib.sha256(Path(name).read_bytes()).hexdigest()
                               for name in files}
    Path('results/native-delay-line.json').write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    main()
