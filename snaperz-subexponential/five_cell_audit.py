"""Reproducible full-shell and binary-input audit of the five-cell theorem."""

import argparse
from collections import Counter
import hashlib
import json
from math import comb
from pathlib import Path

from five_cell_certificate import certificate, verify_certificate
from five_cell_dynamics import FiveCellOrbit, maximum_period, orbit_shift


def compositions(width, mass):
    if width == 1:
        yield (mass,)
        return
    for first in range(mass + 1):
        for tail in compositions(width - 1, mass - first):
            yield (first,) + tail


def reference_sweep(state, work):
    result = list(state)
    for i in range(len(result) - 1):
        a, b = result[i:i + 2]
        if a == 1:
            result[i:i + 2] = b + 1, 0
        elif a >= 2:
            result[i:i + 2] = a - 1, b + 1
        work['local_gates'] += 1
    work['ordinary_sweeps'] += 1
    return tuple(result)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def audit(max_mass=32, big_bits=1000, time_bits=5000, reference_steps=128):
    cases = certificate()
    result = {'symbolic_certificate': verify_certificate(cases)}
    payload = json.dumps(cases, separators=(',', ':')).encode()
    result['symbolic_certificate']['sha256'] = hashlib.sha256(payload).hexdigest()
    reference_work, algorithm_work = Counter(), Counter()
    totals, rows = Counter(), []
    max_constructor_gates = max_constructor_returns = 0
    for mass in range(max_mass + 1):
        unseen = set(compositions(5, mass))
        require(len(unseen) == comb(mass + 4, 4), 'mass-shell enumeration')
        keys, longest, quadratic_states, long_states, cycles = set(), 0, 0, 0, 0
        while unseen:
            source = current = min(unseen)
            orbit = FiveCellOrbit(source, algorithm_work)
            require(orbit.key not in keys, 'orbit key collision')
            keys.add(orbit.key)
            clock, visits = 0, 0
            while clock == 0 or current != source:
                require(current in unseen, 'reference permutation cycle')
                unseen.remove(current)
                work = Counter()
                located = FiveCellOrbit(current, work)
                max_constructor_gates = max(max_constructor_gates, work['local_gates'])
                max_constructor_returns = max(max_constructor_returns, work['section_returns'])
                algorithm_work.update(work)
                require((located.key, located.phase) ==
                        (orbit.key, (orbit.phase + clock) % orbit.period), 'phase address')
                require(orbit.state_at(orbit.phase + clock) == current, 'random access')
                require(orbit.terminal_visits(orbit.phase, clock) == visits, 'prefix count')
                visits += current[-1] == 1
                clock += 1
                current = reference_sweep(current, reference_work)
            require(clock == orbit.period, 'primitive period')
            require(orbit.terminal_visits(orbit.phase, clock) == visits, 'full-lap count')
            longest = max(longest, clock)
            quadratic_states += clock * (orbit.key[0] == 'quadratic')
            long_states += clock * (clock > max(mass + 9, 2 * mass - 4))
            cycles += 1
            totals['states'] += clock
        require(longest == maximum_period(mass), 'maximum period formula')
        if mass >= 5:
            require(quadratic_states == mass * mass + mass - 19, 'quadratic union size')
        if mass >= 7:
            require(long_states == quadratic_states, 'complete long-period exception')
        totals['cycles'] += cycles
        rows.append(dict(mass=mass, states=comb(mass + 4, 4), cycles=cycles,
                         maximum_period=longest, quadratic_states=quadratic_states,
                         states_above_linear_bound=long_states))
    require(totals['states'] == comb(max_mass + 5, 5), 'total shell count')
    result['complete_shells'] = dict(
        maximum_mass=max_mass, totals=dict(totals), rows=rows,
        maximum_constructor_local_gates=max_constructor_gates,
        maximum_constructor_section_returns=max_constructor_returns,
        reference_work=dict(reference_work), algorithm_work=dict(algorithm_work))

    big, duration = 2**big_bits, 2**time_bits + 1729
    controls = [(1,) + tuple(low if high is not None else big * (i + 1) + low
                             for i, (low, high) in enumerate(box))
                for box, _, _ in cases]
    controls += [(big, 0, 0, 0, 0), (big,) * 5,
                 (big, 1, big + 2, 3, 4 * big), (big + 1, 0, big + 3, 1, big)]
    reference_work, algorithm_work, modes = Counter(), Counter(), Counter()
    max_constructor_gates = max_constructor_returns = 0
    control_rows = []
    for number, source in enumerate(controls):
        work = Counter()
        orbit = FiveCellOrbit(source, work)
        max_constructor_gates = max(max_constructor_gates, work['local_gates'])
        max_constructor_returns = max(max_constructor_returns, work['section_returns'])
        require(work['section_returns'] <= 6, 'constructor return bound')
        require(work['stored_section_states'] <= 6, 'constructor storage bound')
        require(orbit.state_at(orbit.phase) == source, 'binary constructor')
        endpoint = orbit.state_at(orbit.phase + duration)
        require(orbit_shift(source, endpoint, work) == duration % orbit.period,
                'binary orbit shift')
        require(reference_sweep(orbit.state_at(orbit.phase - 1), reference_work) == source,
                'binary predecessor')
        current, visits = endpoint, 0
        for _ in range(reference_steps):
            visits += current[-1] == 1
            current = reference_sweep(current, reference_work)
        require(current == orbit.state_at(orbit.phase + duration + reference_steps),
                'binary endpoint interval')
        require(visits == orbit.terminal_visits(orbit.phase + duration, reference_steps),
                'binary observation interval')
        modes[orbit.key[0]] += 1
        algorithm_work.update(work)
        control_rows.append(dict(index=number, mode=orbit.key[0],
                                 mass_bits=sum(source).bit_length(),
                                 period_bits=orbit.period.bit_length(),
                                 reference_terminal_visits=visits))
    result['binary_controls'] = dict(
        controls=len(controls), modes=dict(modes), time_bits=duration.bit_length(),
        reference_interval=reference_steps, rows=control_rows,
        maximum_constructor_local_gates=max_constructor_gates,
        maximum_constructor_section_returns=max_constructor_returns,
        reference_work=dict(reference_work), algorithm_work=dict(algorithm_work))
    root = Path(__file__).resolve().parent
    files = ('five_cell_certificate.py', 'five_cell_dynamics.py',
             'five_cell_audit.py', 'test_five_cell_dynamics.py',
             'four_cell_dynamics.py', 'quadratic_five_cell.py',
             'binary_mass_retiming.py', 'rotation_chamber.py', 'snaperz.py')
    result['source_sha256'] = {
        name: hashlib.sha256((root / name).read_bytes()).hexdigest() for name in files}
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-mass', type=int, default=32)
    parser.add_argument('--big-bits', type=int, default=1000)
    parser.add_argument('--time-bits', type=int, default=5000)
    parser.add_argument('--reference-steps', type=int, default=128)
    parser.add_argument('--output', type=Path, default=Path('results/five-cell-dynamics.json'))
    args = parser.parse_args()
    if min(args.max_mass, args.big_bits, args.time_bits, args.reference_steps) < 0:
        parser.error('nonnegative audit parameters required')
    report = audit(args.max_mass, args.big_bits, args.time_bits, args.reference_steps)
    args.output.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key: report[key] for key in ('symbolic_certificate',)}, indent=2))
    print(json.dumps({'shells': report['complete_shells']['totals'],
                      'binary_controls': report['binary_controls']['controls'],
                      'output': str(args.output)}, indent=2))
