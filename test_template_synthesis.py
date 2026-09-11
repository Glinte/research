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
