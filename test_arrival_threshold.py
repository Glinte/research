from itertools import product
import random

import pytest

from arrival_threshold import SwitchGraph, count_port, run_reference, with_visit_threshold


@pytest.mark.parametrize('n', [1, 2])
def test_threshold_on_every_small_terminating_switch_graph(n):
    for destinations in product(range(-2, n), repeat=2 * n):
        for start in range(n):
            graph = SwitchGraph(destinations[:n], destinations[n:], start)
            sink, counts = run_reference(graph)
            if sink is None:
                continue
            for vertex in range(n):
                for port in (0, 1):
                    actual = counts[vertex][port]
                    for threshold in range(1, actual + 3):
                        query = with_visit_threshold(graph, vertex, port, threshold)
                        result, _ = run_reference(query)
                        assert result == (-2 if actual >= threshold else -1)
                        assert len(query.even) == n + (threshold - 1).bit_length()


def test_counts_with_simulation_as_the_decision_oracle():
    rng = random.Random(47)
    for _ in range(200):
        n = 5
        graph = SwitchGraph(tuple(rng.randrange(-2, n) for _ in range(n)),
                            tuple(rng.randrange(-2, n) for _ in range(n)))
        sink, counts = run_reference(graph)
        if sink is None:
            continue
        for vertex in range(n):
            for port in (0, 1):
                actual = count_port(graph, vertex, port,
                                    lambda query: run_reference(query)[0] == -2)
                assert actual == counts[vertex][port]


@pytest.mark.parametrize('threshold', [1, 2, 3, 7, 8, 9, 31, 32, 33, 127])
def test_counter_alarms_on_exactly_the_requested_visit(threshold):
    # This source loops forever and repeatedly takes its marked even port.
    # Here only the counter gadget is being tested, not the halting reduction.
    source = SwitchGraph((0,), (0,))
    query = with_visit_threshold(source, 0, 0, threshold)
    sink, counts = run_reference(query)
    assert sink == -2
    assert counts[0][0] == threshold
    assert counts[0][1] == threshold - 1


@pytest.mark.parametrize('vertex,port,threshold', [(1, 0, 1), (0, 2, 1), (0, 0, 0), (0, 0, True)])
def test_invalid_threshold_requests(vertex, port, threshold):
    with pytest.raises(ValueError):
        with_visit_threshold(SwitchGraph((-1,), (-2,)), vertex, port, threshold)
