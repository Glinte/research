import json
from itertools import product
from pathlib import Path
from random import Random
import shutil
import subprocess

import pytest

from rotor_controller_filter import boundary_memories, candidate_wirings
from rotor_pair import invoke
from rotor_register import shared_register_graph, shared_register_mask


@pytest.fixture(scope='module')
def native_searches(tmp_path_factory):
    compiler = shutil.which('c++')
    if compiler is None:
        pytest.skip('native search replay requires a C++ compiler')
    root = Path(__file__).parent
    directory = tmp_path_factory.mktemp('rotor-searches')
    binaries = []
    for name in ('rotor_shared_search', 'rotor_controller_search'):
        binary = directory / name
        subprocess.run([compiler, '-O3', '-std=c++17', '-Wall', '-Wextra', '-pedantic',
                        str(root / f'{name}.cpp'), '-o', str(binary)], check=True,
                       capture_output=True, text=True)
        binaries.append(binary)
    return binaries


@pytest.fixture(scope='module')
def filtered_wirings():
    return candidate_wirings()[0]


def wiring_code(routing, base):
    return sum(value * base**i for i, value in enumerate(routing))


def reference_outputs(routing, auxiliary):
    graph = shared_register_graph(3, routing, auxiliary_switches=auxiliary)
    if auxiliary:
        memories = boundary_memories()
    else:
        states = [(3, 0, 0), (2, 1, 0), (1, 1, 1), (1, 2, 0), (2, 0, 1)]
        memories = [shared_register_mask(s, c, 3) for s in states for c in range(2)]
    outputs = []
    for memory in memories:
        sink, after = invoke(graph, memory)
        outputs.append(after if sink == -1 else -1)
    return outputs


@pytest.mark.parametrize('auxiliary', [0, 1])
def test_native_traces_against_independent_python(native_searches, filtered_wirings, auxiliary):
    rng = Random(50 + auxiliary)
    base, ports = 8 + auxiliary, 8 + 2 * auxiliary
    routings = [tuple(rng.randrange(base) for _ in range(ports)) for _ in range(100)]
    routings += [(0,) * ports, (base - 1,) * ports]
    if auxiliary:
        routings += rng.sample(list(filtered_wirings), 25)
    for routing in routings:
        actual = json.loads(subprocess.check_output(
            [str(native_searches[auxiliary]), str(wiring_code(routing, base))], text=True))
        assert actual == reference_outputs(routing, auxiliary)


def test_lazy_completion_counts_against_small_exhaustive_domains(native_searches, filtered_wirings):
    rng = Random(52)
    prefixes = [(8,) * 7, (0,) * 7]
    prefixes += [r[:7] for r in rng.sample(list(filtered_wirings), 4)]
    memories = boundary_memories()
    for prefix in prefixes:
        expected_failures = [0] * 10
        expected_solutions = 0
        for rest in product(range(9), repeat=3):
            graph = shared_register_graph(3, prefix + rest, auxiliary_switches=1)
            for t, memory in enumerate(memories):
                sink, after = invoke(graph, memory)
                if sink != -1 or after != memories[(t + 1) % 10]:
                    expected_failures[t] += 1
                    break
            else:
                expected_solutions += 1
        actual = json.loads(subprocess.check_output(
            [str(native_searches[1]), '--prefix', ','.join(map(str, prefix))], text=True))
        assert actual['wirings'] == 9**3
        assert actual['failures_by_first_failed_boundary'] == expected_failures
        assert actual['solutions'] == expected_solutions


def test_filter_potentials_satisfy_actual_graph_equations(filtered_wirings):
    rng = Random(53)
    memories = boundary_memories()
    for routing in rng.sample(list(filtered_wirings), 100):
        slope, k0, k1, k2, mu = filtered_wirings[routing]
        slopes = (slope, (slope + 2) % 10, (slope + 2) % 10)
        potential = [(k + (i + 1) * d) % 10 for k, d in zip((k0, k1, k2), slopes)
                     for i in range(3)] + [1, mu]
        graph = shared_register_graph(3, routing, auxiliary_switches=1)
        weight = lambda v: 0 if v < 0 else potential[v]
        charges = []
        for v, (even, odd) in enumerate(zip(graph.even, graph.odd)):
            assert (2 * potential[v] - weight(even) - weight(odd)) % 10 == 0
            charges.append((potential[v] - weight(even)) % 10)
        phases = [sum(w for i, w in enumerate(charges) if memory >> i & 1) % 10
                  for memory in memories]
        assert [(p - phases[0]) % 10 for p in phases] == list(range(10))
