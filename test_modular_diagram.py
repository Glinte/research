from pathlib import Path

import pytest

from distance_diagram import DistanceDiagram
from modular_diagram import ModularDiagram
from size_obstruction import check
from snaperz import sweep


@pytest.mark.parametrize("n", range(1, 9))
@pytest.mark.parametrize("order", ["forward", "reverse"])
def test_modular_conversion_matches_all_phases(n, order):
    root = (n,) + (0,) * (n - 1)
    cycle, x = [], root
    while not cycle or x != root:
        cycle.append(x)
        x = sweep(x)
    p = len(cycle)
    integer = DistanceDiagram(n, order)
    expr, _ = integer.from_rows((x, (-t) % p) for t, x in enumerate(cycle))
    modular = ModularDiagram(n, p, order)
    converted = modular.from_integer(integer, expr)
    built, _ = modular.from_rows((x, (-t) % p) for t, x in enumerate(cycle))
    assert built == converted
    for t, x in enumerate(cycle):
        assert modular.evaluate(converted, x) == (-t) % p
    assert modular.stats(converted)["nodes"] <= integer.stats(expr)["nodes"]


def test_modular_wrapping_can_compress_more_than_integer_offsets():
    rows = [((0, 0), 1), ((0, 1), 5), ((1, 0), 6), ((1, 1), 2)]
    integer = DistanceDiagram(2)
    expr, _ = integer.from_rows(rows)
    modular = ModularDiagram(2, 8)
    converted = modular.from_integer(integer, expr)
    assert integer.stats(expr)["nodes"] == 3
    assert modular.stats(converted)["nodes"] == 2
    for state, phase in rows:
        assert modular.evaluate(converted, state) == phase


def test_checked_counterexample_to_same_size_modular_lift():
    path = Path(__file__).parent / "certificates" / "round37-L14.json"
    result = check(path)
    assert result["distances"] == [152, 146, 86, 114]
    assert result["mixed_difference_mod_period"] == 34
    assert result["membership_nodes"] == 300
    assert result["integer_nodes"] == result["modular_nodes"] == 323
