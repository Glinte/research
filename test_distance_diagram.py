import pytest

from distance_diagram import DistanceDiagram, Expr
from snaperz import reference_count, states, sweep


def orbit(n):
    root = (n,) + (0,) * (n - 1)
    result, x = [root], sweep(root)
    while x != root:
        result.append(x)
        x = sweep(x)
    return result


@pytest.mark.parametrize("n", range(2, 7))
@pytest.mark.parametrize("order", ["forward", "reverse"])
def test_symbolic_local_composition_on_partial_labelled_domains(n, order):
    domain = list(states(n))
    rows = {x: sum((i + 1) * a * a for i, a in enumerate(x)) % 17 - 4
            for j, x in enumerate(domain) if j % 3 != 1}
    diagram = DistanceDiagram(n, order)
    expr, _ = diagram.from_rows(rows.items())
    transformed = diagram.precompose_sweep(expr)
    for x in domain:
        assert diagram.evaluate(expr, x) == rows.get(x)
        assert diagram.evaluate(transformed, x) == rows.get(sweep(x))
    assert diagram.stats(transformed)["cardinality"] == len(rows)


@pytest.mark.parametrize("n", range(1, 9))
@pytest.mark.parametrize("order", ["forward", "reverse"])
def test_distance_certificates(n, order):
    cycle = orbit(n)
    p = len(cycle)
    diagram = DistanceDiagram(n, order)
    expr, _ = diagram.from_rows((x, (-t) % p) for t, x in enumerate(cycle))
    midpoint = cycle[p // 2] if p % 2 == 0 else None
    assert diagram.verify(expr, p, midpoint)
    assert diagram.stats(expr)["cardinality"] == reference_count(n)["period"]
    membership = diagram.membership(expr)
    assert diagram.stats(membership)["maximum"] == 0
    for t, x in enumerate(cycle):
        assert diagram.evaluate(expr, x) == (-t) % p
        assert diagram.evaluate(membership, x) == 0


def test_reject_corrupted_rank_map_and_midpoint():
    cycle = orbit(6)
    p = len(cycle)
    diagram = DistanceDiagram(6)
    expr, _ = diagram.from_rows((x, (-t) % p) for t, x in enumerate(cycle))
    assert not diagram.verify(expr, p + 1, cycle[p // 2])
    assert not diagram.verify(expr, p, cycle[0])
    corrupted = diagram.replace(expr, cycle[1], p - 2)
    corrupted = diagram.replace(corrupted, cycle[2], p - 1)
    assert not diagram.verify(corrupted, p, cycle[p // 2])


def test_binary_counter_positive_control_without_enumeration():
    n = 80
    diagram = DistanceDiagram(n)
    expr = Expr(0, 0)
    for i in reversed(range(n)):
        expr = diagram.make(i, {0: expr, 1: diagram.shift(expr, 1 << (n - i - 1))})
    assert diagram.stats(expr) == {"nodes": n, "edges": 2 * n,
                                   "cardinality": 1 << n, "minimum": 0,
                                   "maximum": (1 << n) - 1, "minimizers": 1}
    assert diagram.evaluate(expr, (1,) * n) == (1 << n) - 1
    assert diagram.evaluate(expr, (0,) * n) == 0


def test_constant_offsets_share_residual_nodes():
    diagram = DistanceDiagram(2)
    expr, _ = diagram.from_rows([((0, 0), 7), ((0, 1), 10), ((1, 0), 12), ((1, 1), 15)])
    assert diagram.stats(expr)["nodes"] == 2
    _, edges = diagram.nodes[expr.node]
    assert edges[0][2] == edges[1][2]
    assert edges[1][1] - edges[0][1] == 5
