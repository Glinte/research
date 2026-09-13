from dataclasses import replace
from random import Random

from rotor_pair import invoke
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
