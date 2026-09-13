from dataclasses import replace
from itertools import product
import json
from pathlib import Path
from random import Random
import shutil
import subprocess

import pytest

from rotor_pair import invoke
from audit_position_survivors import audit
from rotor_position import (expected_memory, obstruction_certificate,
                            position_graph, trace)
from snaperz import sweep


def test_no_scratch_certificate():
    cert = obstruction_certificate()
    assert cert['occupancy_balance'] == (0, 0, 0)
    assert cert['required_period'] == 10
    assert cert['forced_zero_multiple'] == 8
    assert 8 % 10 != 0
    xs = cert['sweep_states']
    assert [sweep(x) for x in xs] == xs[1:] + xs[:1]


def test_boundary_period_and_scratch_repetition_bound():
    memories = [expected_memory(t) for t in range(20)]
    states = [(t & 1, m) for t, m in enumerate(memories)]
    assert len(set(states)) == 20
    assert all(expected_memory(t + 20) == expected_memory(t) for t in range(20))
    # At a fixed aligned boundary there are only two complete memories.
    for a in range(2):
        for b in range(2):
            aligned = [expected_memory(0), expected_memory(20) | (a << 11),
                       expected_memory(40) | (b << 11)]
            assert len(set(aligned)) <= 2


def test_continuous_trace_against_independent_sink_segments():
    rng = Random(52)
    for auxiliary in (False, True):
        choices, ports = 8 + int(auxiliary), 10 + 2 * int(auxiliary)
        for _ in range(100):
            routing = tuple(rng.randrange(choices) for _ in range(ports))
            graph = position_graph(routing, auxiliary=auxiliary)
            actual = trace(routing, auxiliary=auxiliary)
            memory = expected_memory(0)
            memories = [memory]
            for t in range(40):
                start = 9 + (t & 1)
                # Execute the starting milestone once, then replace both
                # milestone destinations by sinks for a separate reference.
                bit = (memory >> start) & 1
                memory ^= 1 << start
                vertex = (graph.odd if bit else graph.even)[start]
                if vertex in (9, 10):
                    sink = 8 - vertex
                else:
                    dest = lambda v: 8 - v if v in (9, 10) else v
                    segment = replace(graph, even=tuple(map(dest, graph.even)),
                                      odd=tuple(map(dest, graph.odd)), start=vertex)
                    sink, memory = invoke(segment, memory)
                if sink != -1 - ((t + 1) & 1) or memory & 2047 != expected_memory(t + 1):
                    assert actual['failed_boundary'] == t
                    break
                memories.append(memory)
            else:
                assert actual['failed_boundary'] is None
            assert actual['memories'] == memories


@pytest.fixture(scope='module')
def native_position_search(tmp_path_factory):
    compiler = shutil.which('c++')
    if compiler is None:
        pytest.skip('native search audit requires a C++ compiler')
    binary = tmp_path_factory.mktemp('position-search') / 'search'
    subprocess.run([compiler, '-O3', '-std=c++17', '-Wall', '-Wextra', '-pedantic',
                    str(Path(__file__).with_name('rotor_position_search.cpp')), '-o', str(binary)],
                   check=True, capture_output=True, text=True)
    return binary


def test_native_complete_wirings_against_reference(native_position_search):
    rng = Random(5201)
    routings = [tuple(rng.randrange(9) for _ in range(12)) for _ in range(200)]
    routings += [(0,) * 12, (8,) * 12, (0,2,7,4,6,0,1,1,6,3,0,0)]
    for routing in routings:
        code = sum(v * 9**i for i, v in enumerate(routing))
        actual = json.loads(subprocess.check_output(
            [str(native_position_search), '--code', str(code)], text=True))
        expected = trace(routing)
        failures = [0] * 40
        if expected['failed_boundary'] is not None:
            failures[expected['failed_boundary']] = 1
        assert actual['completed']
        assert actual['covered_wirings'] == actual['wirings'] == 1
        assert actual['failures_by_first_failed_boundary'] == failures
        assert actual['solutions'] == int(expected['failed_boundary'] is None)


def test_lazy_search_against_small_exhaustive_domains(native_position_search):
    rng = Random(5202)
    prefixes = [(0,) * 9, (8,) * 9, (0,2,7,4,6,0,1,1,6)]
    prefixes += [tuple(rng.randrange(9) for _ in range(9)) for _ in range(3)]
    for prefix in prefixes:
        failures, solutions = [0] * 40, 0
        for rest in product(range(9), repeat=3):
            result = trace(prefix + rest)
            if result['failed_boundary'] is None:
                solutions += 1
            else:
                failures[result['failed_boundary']] += 1
        actual = json.loads(subprocess.check_output(
            [str(native_position_search), '--prefix', ','.join(map(str, prefix))], text=True))
        assert actual['completed']
        assert actual['covered_wirings'] == actual['wirings'] == 9**3
        assert actual['solutions'] == solutions
        assert actual['failures_by_first_failed_boundary'] == failures


def test_exported_survivors_are_disjoint_and_replay(native_position_search, tmp_path):
    export = tmp_path / 'fifth.jsonl'
    result = json.loads(subprocess.check_output(
        [str(native_position_search), '--prefix', '0,2,7,4,6,0,1,1,6',
         '--export-fifth', str(export)], text=True))
    verified = audit(export)
    assert verified['independent_complete_replays'] > 0
    assert verified['independent_complete_replays'] == result['failures_by_first_failed_boundary'][4]
    assert verified['all_pass_first_four_gates_and_fail_fifth']
