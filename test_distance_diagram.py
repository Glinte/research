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


def test_serialized_certificate_verifies_without_scalar_sweep(tmp_path, monkeypatch):
    import snaperz
    from distance_certificate import save, verify_file

    cycle = orbit(6)
    p = len(cycle)
    diagram = DistanceDiagram(6)
    expr, _ = diagram.from_rows((x, (-t) % p) for t, x in enumerate(cycle))
    path = tmp_path / "certificate.json"
    save(path, diagram, expr, p, cycle[p // 2])

    def forbidden(*args):
        raise AssertionError("verification must not use scalar sweeps")

    monkeypatch.setattr(snaperz, "sweep", forbidden)
    assert verify_file(path) == {"n": 6, "verified": True, "period": 14, "epsilon": 1, "pulses": 23}


def test_serialized_certificate_rejects_duplicate_edges(tmp_path):
    import json
    from distance_certificate import load, save

    diagram = DistanceDiagram(1)
    expr, _ = diagram.from_rows([((1,), 0)])
    path = tmp_path / "certificate.json"
    save(path, diagram, expr, 1, None)
    data = json.loads(path.read_text())
    data["nodes"][0]["edges"] *= 2
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="invalid edge"):
        load(path)


def width_profile(diagram, expr):
    profile = [0] * diagram.n
    for node in diagram.reachable(expr):
        profile[diagram.nodes[node][0]] += 1
    return profile


@pytest.mark.parametrize("order", ["forward", "reverse"])
def test_one_gate_can_change_only_one_cut_width(order):
    n = 6
    diagram = DistanceDiagram(n, order)
    expr, _ = diagram.from_rows((x, sum((i + 2) * a * a for i, a in enumerate(x)) % 19)
                                for j, x in enumerate(states(n)) if j % 3)
    before = width_profile(diagram, expr)
    for i in range(n - 1):
        after = width_profile(diagram, diagram.precompose_gate(expr, i))
        changed_cut = i + 1 if order == "forward" else n - 1 - i
        assert all(a == b for cut, (a, b) in enumerate(zip(before, after)) if cut != changed_cut)


@pytest.mark.parametrize("order", ["forward", "reverse"])
def test_valid_countdown_intermediates_obey_per_cut_bound(order):
    n = 16
    cycle = orbit(n)
    p = len(cycle)
    diagram = DistanceDiagram(n, order)
    expr, _ = diagram.from_rows((x, (-t) % p) for t, x in enumerate(cycle))
    before = width_profile(diagram, expr)
    current = expr
    for i in reversed(range(n - 1)):
        current = diagram.precompose_gate(current, i)
        after = width_profile(diagram, current)
        assert all(abs(a - b) <= 1 for a, b in zip(before, after))
        if order == "forward":
            assert after == before


def test_explicit_node_budget_rejects_before_further_composition():
    from distance_diagram import CertificateSizeExceeded

    diagram = DistanceDiagram(3)
    expr, _ = diagram.from_rows([((3, 0, 0), 0)])
    with pytest.raises(CertificateSizeExceeded):
        diagram.precompose_sweep(expr, node_limit=0)


def test_exponentially_large_catalan_domain_positive_control():
    # Concatenations of (1,1) and (2,0) are all Catalan. This family is not
    # asserted to be invariant under the Snaperz sweep.
    bits = 40
    diagram = DistanceDiagram(2 * bits)
    expr = Expr(0, 0)
    for i in reversed(range(bits)):
        zero = diagram.make(2 * i + 1, {1: expr})
        one = diagram.make(2 * i + 1, {0: expr})
        expr = diagram.make(2 * i, {1: zero, 2: diagram.shift(one, 1 << (bits - i - 1))})
    metrics = diagram.stats(expr)
    assert metrics["nodes"] == 3 * bits
    assert metrics["cardinality"] == 1 << bits
    assert metrics["maximum"] == (1 << bits) - 1
    assert diagram.evaluate(expr, (1, 1) * bits) == 0
    assert diagram.evaluate(expr, (2, 0) * bits) == (1 << bits) - 1
