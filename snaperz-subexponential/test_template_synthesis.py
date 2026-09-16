from fractions import Fraction

import pytest

from distance_diagram import DistanceDiagram
from snaperz import states, sweep
from template_synthesis import (ExactSystem, Template, catalan_domain, first_state,
                                gate, prefix_color, select_value)


@pytest.mark.parametrize("n", range(1, 9))
def test_symbolic_catalan_builder(n):
    diagram, domain = catalan_domain(n)
    expected = set(states(n))
    assert diagram.stats(domain)["cardinality"] == len(expected)
    for state in expected:
        assert diagram.evaluate(domain, state) == 0


@pytest.mark.parametrize("n", range(3, 10))
def test_prefix_color_is_invariant(n):
    for x in states(n):
        assert prefix_color(x[:3]) == prefix_color(sweep(x)[:3])
    diagram, domain = catalan_domain(n, color=0)
    assert diagram.stats(domain)["cardinality"] == sum(prefix_color(x[:3]) == 0 for x in states(n))


@pytest.mark.parametrize("n", range(1, 9))
def test_symbolic_equations_match_enumerated_equation_space(n):
    diagram, domain = catalan_domain(n)
    template = Template(diagram, domain)
    symbolic, _ = template.equations()
    direct = ExactSystem(template.variables)
    for x in states(n):
        row = template.path_features(sweep(x))
        for j, value in template.path_features(x).items():
            row[j] = row.get(j, 0) - value
        direct.add(row)
    assert len(symbolic.pivots) == len(direct.pivots) == template.variables
    assert not symbolic.inconsistent
    assert template.variables == (n + 1) * n * (n - 1) // 6


@pytest.mark.parametrize("n", range(1, 14))
def test_countdown_synthesis_from_unlabelled_canonical_domain(n, monkeypatch):
    root = (n,) + (0,) * (n - 1)
    cycle, x = [], root
    while not cycle or x != root:
        cycle.append(x)
        x = sweep(x)
    diagram = DistanceDiagram(n)
    domain, _ = diagram.from_rows((x, 0) for x in cycle)
    template = Template(diagram, domain)
    system, _ = template.equations(countdown=True)
    assert not system.inconsistent
    values = system.solution()
    assert all(value.denominator == 1 for value in values)
    expr, scale = template.instantiate(values)
    assert scale == 1
    expr = diagram.shift(expr, -diagram.evaluate(expr, root))
    p = len(cycle)
    for t, x in enumerate(cycle):
        assert diagram.evaluate(expr, x) == (-t) % p
    midpoint = None
    if p % 2 == 0:
        selected, _ = select_value(diagram, expr, p // 2)
        assert diagram.stats(selected)["cardinality"] == 1
        midpoint = first_state(diagram, selected)
        assert midpoint == cycle[p // 2]
    assert diagram.verify(expr, p, midpoint)


def test_multiple_cycles_and_noninvariant_domains_rejected():
    diagram, domain = catalan_domain(4)
    system, _ = Template(diagram, domain).equations(countdown=True)
    assert system.inconsistent
    bad = DistanceDiagram(3)
    singleton, _ = bad.from_rows([((3, 0, 0), 0)])
    with pytest.raises(ValueError, match="not invariant"):
        Template(bad, singleton).equations(countdown=True)


def test_real_linear_system_affine_and_homogeneous():
    system = ExactSystem(2)
    system.add({0: 2, 1: 1, 2: -1})
    system.add({0: 1, 1: -1})
    assert system.solution() == [Fraction(1, 3), Fraction(1, 3)]
    system.add({0: 1, 2: -1})
    assert system.inconsistent
    homogeneous = ExactSystem(2)
    homogeneous.add({0: 2, 1: -1})
    assert homogeneous.kernel() == [[Fraction(1, 2), Fraction(1)]]


def test_linear_gate_stream_matches_reference():
    for x in states(6):
        carrier, emitted = x[0], []
        for a in x[1:]:
            value, carrier = gate(carrier, a)
            emitted.append(value)
        assert tuple(emitted + [carrier]) == sweep(x)


@pytest.mark.parametrize("n", [5, 8, 12, 20])
def test_constructive_prefix_component_paths(n):
    from invariant_obstruction import path_to_anchor, prefix_step, valid_prefix

    for a in range(1, n + 1):
        for b in range(n - a + 1):
            for c in range(n - a - b + 1):
                prefix = (a, b, c)
                if not valid_prefix(n, prefix):
                    continue
                color = prefix_color(prefix)
                path = path_to_anchor(n, prefix)
                for old, lookahead, new in path:
                    assert valid_prefix(n, new)
                    assert prefix_step(old, lookahead) == new
                    assert prefix_color(new) == color
                final = path[-1][2] if path else prefix
                assert final == ((2, 2, 0) if color else (1, 1, 1))


def test_synthesis_does_not_use_scalar_orbit_or_supplied_phase_labels(monkeypatch):
    from pathlib import Path
    import snaperz
    from distance_certificate import load

    diagram, labelled, _, _ = load(Path(__file__).parent / "certificates" / "round36-L24.json")
    domain = diagram.membership(labelled)
    diagram.collect(domain)

    def forbidden(*args):
        raise AssertionError("synthesis cannot enumerate states or run scalar sweeps")

    monkeypatch.setattr(snaperz, "sweep", forbidden)
    monkeypatch.setattr(snaperz, "states", forbidden)
    template = Template(diagram, domain)
    system, _ = template.equations(countdown=True)
    assert not system.inconsistent
    expr, scale = template.instantiate(system.solution())
    assert scale == 1
    root = (24,) + (0,) * 23
    expr = diagram.shift(expr, -diagram.evaluate(expr, root))
    midpoint_domain, _ = select_value(diagram, expr, 471)
    assert diagram.verify(expr, 942, first_state(diagram, midpoint_domain))


@pytest.mark.parametrize("n", [3, 4, 5, 8, 12, 20, 30])
def test_exact_root_color_cardinality(n):
    from invariant_obstruction import root_color_cardinality

    diagram, domain = catalan_domain(n, color=0)
    assert diagram.stats(domain)["cardinality"] == root_color_cardinality(n)


@pytest.mark.parametrize("memory", [1, 2, 3])
def test_memory_templates_and_combined_invariant(memory):
    from refinement_experiment import combined_invariant

    n = 6
    diagram, domain = catalan_domain(n)
    template = Template(diagram, domain, memory=memory)
    system, _ = template.equations()
    weights, count = combined_invariant(system, n)
    assert count > 0
    expr, scale = template.instantiate(weights)
    assert scale == 1
    # Equality of the mixed-radix value must preserve the entire invariant
    # vector, not merely define some invariant that loses distinctions.
    basis = system.kernel()
    signatures = {}
    for x in states(n):
        assert diagram.evaluate(expr, x) == diagram.evaluate(expr, sweep(x))
        features = template.path_features(x)
        signature = tuple(sum(vector[j] * value for j, value in features.items())
                          for vector in basis)
        combined = diagram.evaluate(expr, x)
        assert signatures.setdefault(combined, signature) == signature
    assert len(signatures) == len(set(signatures.values()))
    # Compare exact product-generated constraints to explicit state equations.
    direct = ExactSystem(template.variables)
    for x in states(n):
        row = template.path_features(sweep(x))
        for j, value in template.path_features(x).items():
            row[j] = row.get(j, 0) - value
        direct.add(row)
    assert len(system.pivots) == len(direct.pivots)


def test_end_to_end_refinement_without_orbit_traversal(monkeypatch, tmp_path, capsys):
    import snaperz
    from distance_certificate import verify_file
    from refinement_experiment import refine

    def forbidden(*args):
        raise AssertionError("end-to-end refinement must not enumerate the orbit")

    monkeypatch.setattr(snaperz, "states", forbidden)
    monkeypatch.setattr(snaperz, "sweep", forbidden)
    output = tmp_path / "synthesized.json"
    assert refine(6, memory=3, output=output)
    assert verify_file(output) == {"n": 6, "verified": True, "period": 14, "epsilon": 1, "pulses": 23}


def test_builder_rejects_invalid_or_empty_domains():
    for n, color in [(0, None), (3, 2), (1, 1), (2, 1)]:
        with pytest.raises(ValueError):
            catalan_domain(n, color)
