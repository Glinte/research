"""Verify the first dyadic-band failure and its canonical clock consequence."""

from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from balanced_prefix_erasures import PrefixEraser
from scalar_counter import _advance


def literal(width, cap):
    state = [1] * width
    ticks = gates = 0
    while state and ticks < cap:
        gates += len(state) - 1
        _advance(state)
        if state[-1] == 1:
            state.pop()
        ticks += 1
    return {'width': width, 'cap': cap, 'ticks': ticks, 'gates': gates,
            'status': 'empty' if not state else 'step_cap', 'state': state}


def canonical(width, cap):
    state = [width] + [0] * (width - 1)
    visits = 0
    for period in range(1, cap + 1):
        visits += state[-1]
        _advance(state)
        if state[0] == width:
            parity = visits % 2 if width >= 2 else 0
            return {'width': width, 'status': 'complete', 'period': period,
                    'terminal_visits': visits,
                    'pulses': (1 + parity) * period - width + 1,
                    'sweeps': period, 'gates': period * (width - 1)}
    return {'width': width, 'status': 'step_cap', 'sweeps': cap,
            'gates': cap * (width - 1)}


def audit():
    here = Path(__file__).resolve().parent
    command = ['g++', '-O3', '-std=c++17', '-Wall', '-Wextra', '-Werror']
    with TemporaryDirectory(prefix='snaperz-prefix-erasure-') as temporary:
        executable = Path(temporary) / 'prefix-erasure'
        subprocess.run(command + [str(here / 'prefix_erasure_probe.cpp'),
                                  '-o', str(executable)], check=True,
                       capture_output=True, text=True)

        def compiled(width, cap, mode):
            result = subprocess.run([str(executable), str(width), str(cap), mode],
                                    check=True, capture_output=True, text=True)
            return json.loads(result.stdout)

        small = compiled(40, 3000, 'coupled')
        small_python = PrefixEraser((1,) * 40)
        reference = small_python.advance(3000)
        assert small['status'] == reference['status'] == 'empty'
        assert small['ticks'] == reference['ticks']
        assert small['gates'] == reference['work']['gates']
        assert small['marker_updates'] == reference['work']['marker_updates']
        for first, second in zip(small['erased'], reference['erased'], strict=True):
            assert all(first[key] == second[key] for key in first)

        boundary = compiled(320, 439773, 'coupled')
        extended = compiled(256, 20_000_000, 'coupled')
        direct_extended = compiled(224, 20_000_000, 'literal')
        assert extended['state'] == direct_extended['state']
        assert extended['ticks'] == direct_extended['ticks'] == 20_000_000
        assert extended['status'] == direct_extended['status'] == 'step_cap'
        assert len(extended['state']) == 172
        assert extended['remaining_groups'] == [
            {'first_width': 224, 'last_width': 256, 'remaining_width': 172,
             'erasure_time_lower_bound': 20_000_172}]

    assert [(e['first_width'], e['last_width'], e['time'])
            for e in boundary['erased']] == [
                (1, 1, 1), (2, 3, 3), (4, 7, 9), (8, 15, 23),
                (16, 31, 451), (32, 63, 2323), (64, 223, 439773)]
    assert [(g['first_width'], g['last_width'], g['remaining_width'])
            for g in boundary['remaining_groups']] == [(224, 319, 172), (320, 320, 266)]
    times = {n: event['time'] for event in boundary['erased']
             for n in range(event['first_width'], event['last_width'] + 1)}
    for n in range(1, 224):
        assert times[n] == times[1 << (n.bit_length() - 1)]
    assert times[128] == times[223] == 439773

    # Different implementation/language, with no shared marker propagation.
    direct223, direct224 = literal(223, 439773), literal(224, 439773)
    assert direct223['status'] == 'empty' and direct223['ticks'] == 439773
    assert len(direct224['state']) == 172
    assert direct224['state'] == boundary['state'][:172]

    clock_controls = []
    for n in range(1, 41):
        row = canonical(n, 1_000_000)
        assert row['status'] == 'complete'
        row['erasure_time'] = small_python.times[n]
        assert row['pulses'] >= row['erasure_time']
        if n not in (2, 4):
            assert row['period'] >= row['erasure_time'] + n - 1
        else:
            assert row['period'] < row['erasure_time'] + n - 1
        clock_controls.append(row)

    cpp_records = [small, boundary, extended, direct_extended]
    python_records = [direct223, direct224]
    totals = {'cpp_sweeps': sum(r['ticks'] for r in cpp_records),
              'cpp_gates': sum(r['gates'] for r in cpp_records),
              'cpp_marker_updates': sum(r['marker_updates'] for r in cpp_records),
              'python_literal_sweeps': sum(r['ticks'] for r in python_records),
              'python_literal_gates': sum(r['gates'] for r in python_records),
              'python_small_coupled_work': reference['work'],
              'canonical_control_sweeps': sum(r['sweeps'] for r in clock_controls),
              'canonical_control_gates': sum(r['gates'] for r in clock_controls)}
    files = ['balanced_prefix_erasures.py', 'prefix_erasure_probe.cpp',
             'erasure_front_audit.py', 'test_balanced_prefix_erasures.py',
             'snaperz.py', 'scalar_counter.py']
    hashes = {name: sha256((here / name).read_bytes()).hexdigest() for name in files}
    return {'result': 'The first failure of H_n=H_(2^floor(log_2 n)) is n=224',
            'compiler_command': command, 'small_cpp_python_comparison': small,
            'all_prefix_boundary': boundary, 'long_coupled_run': extended,
            'long_standalone_run': direct_extended,
            'independent_python_boundary_runs': python_records,
            'canonical_clock_controls': clock_controls,
            'certified_lower_bounds_at_224': {
                'erasure_time': 20_000_172, 'canonical_period': 20_000_395,
                'physical_pulses': 20_000_172},
            'work_totals': totals, 'source_sha256': hashes,
            'limitations': [
                'the two C++ modes share the gate kernel; Python independently verifies the boundary',
                'step-cap records provide survival bounds, not exact erasure times or periods',
                'the 32-cell all-width plateau identity remains valid',
                'no asymptotic lower bound or subexponential counter is established']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
