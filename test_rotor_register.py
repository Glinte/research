from dataclasses import replace
from itertools import product

import pytest

from rotor_pair import invoke
from rotor_register import (path_register, register_step, register_value,
                            shared_register_decode, shared_register_decomposition,
                            shared_register_graph,
                            shared_register_mask)


@pytest.mark.parametrize('modulus', range(2, 65))
def test_register_values_updates_and_boundary_outputs(modulus):
    graph = path_register(modulus)
    for value in range(modulus):
        for direction in (-1, 1):
            sink, after = register_step(graph, (1 << value) - 1, direction)
            assert register_value(after, modulus) == (value + direction) % modulus
            expected_sink = (-2 if value == modulus - 1 else -1) if direction == 1 else (
                -1 if value == 0 else -2)
            assert sink == expected_sink


@pytest.mark.parametrize('modulus', [2, 3, 5, 9, 16])
def test_arbitrary_successive_commands_keep_shared_memory(modulus):
    graph = path_register(modulus)
    for value in range(modulus):
        for commands in product((-1, 1), repeat=6):
            expected = value
            phase = (1 << value) - 1
            for direction in commands:
                _, phase = register_step(graph, phase, direction)
                expected = (expected + direction) % modulus
                assert register_value(phase, modulus) == expected


def test_three_register_template_uses_the_same_middle_storage():
    bound = 3
    # Every register exit halts. The clock's two phases enter opposite
    # ends of the very same middle register, implementing +1 then -1.
    graph = shared_register_graph(bound, (7, 7, 7, 7, 7, 7, 2, 3))
    phase = shared_register_mask((1, 1, 1), 0, bound)
    sink, phase = invoke(graph, phase)
    assert sink == -1
    assert shared_register_decode(phase, bound) == ((1, 2, 1), 1)
    sink, phase = invoke(graph, phase)
    assert sink == -1
    assert shared_register_decode(phase, bound) == ((1, 1, 1), 0)


def test_invalid_register_inputs():
    for modulus in [0, 1, 2.5, True]:
        with pytest.raises(ValueError):
            path_register(modulus)
    for mask in [-1, 2, 5, 8]:
        with pytest.raises(ValueError):
            register_value(mask, 4)
    with pytest.raises(ValueError):
        register_step(path_register(3), 0, 0)


def test_direct_entry_invocations_match_the_register_interface():
    graph = path_register(6)
    for value in range(6):
        phase = (1 << value) - 1
        assert register_step(graph, phase, 1) == invoke(graph, phase)
        assert register_step(graph, phase, -1) == invoke(replace(graph, start=4), phase)


@pytest.mark.parametrize('bound', [2, 3, 7, 64])
@pytest.mark.parametrize('auxiliary', [0, 1, 3])
def test_decomposition_covers_every_allowed_routing_edge(bound, auxiliary):
    bags, edges = shared_register_decomposition(bound, auxiliary)
    assert max(map(len, bags)) - 1 <= 7 + auxiliary
    assert len(edges) == len(bags) - 1
    neighbors = [set() for _ in bags]
    for a, b in edges:
        neighbors[a].add(b)
        neighbors[b].add(a)
    vertices = set(range(3 * bound + 1 + auxiliary)) | {-1}
    assert set().union(*bags) == vertices
    for vertex in vertices:
        containing = {i for i, bag in enumerate(bags) if vertex in bag}
        reached = {next(iter(containing))}
        pending = list(reached)
        while pending:
            i = pending.pop()
            for j in (neighbors[i] & containing) - reached:
                reached.add(j)
                pending.append(j)
        assert reached == containing
    # The union covers every choice at every free port: all wirings.
    for destination in range(8 + auxiliary):
        graph = shared_register_graph(bound, (destination,) * (8 + 2 * auxiliary), auxiliary)
        for source, targets in enumerate(zip(graph.even, graph.odd)):
            assert all(any(source in bag and target in bag for bag in bags) for target in targets)
