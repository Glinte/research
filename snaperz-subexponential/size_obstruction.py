"""Check a finite obstruction to lifting membership nodes by modular offsets.

This does not refute subexponential certificate size as L tends to infinity.
"""

import argparse
import json
from pathlib import Path

from distance_certificate import load
from distance_diagram import Expr
from modular_diagram import ModularDiagram


PREFIX_1 = (2, 0, 2, 0, 2, 0, 2, 0, 4)
PREFIX_2 = (2, 0, 4, 0, 0, 1, 1, 0, 4)
SUFFIX_1 = (0, 0, 1, 1, 0)
SUFFIX_2 = (0, 2, 0, 0, 0)


def residual(diagram, expr, prefix):
    if diagram.order != "forward":
        raise ValueError("this witness uses forward coordinate order")
    for a in prefix:
        edges = diagram.nodes[expr.node][1]
        weight, child = next((weight, child) for value, weight, child in edges if value == a)
        expr = diagram.shift(Expr(weight, child), expr.offset)
    return expr


def check(path):
    diagram, expr, period, midpoint = load(path)
    if diagram.n != 14 or period != 198 or not diagram.verify(expr, period, midpoint):
        raise ValueError("expected a verified length-14 certificate")
    membership = diagram.membership(expr)
    left = residual(diagram, membership, PREFIX_1)
    right = residual(diagram, membership, PREFIX_2)
    assert left == right
    assert diagram.stats(left)["cardinality"] == 2
    values = [diagram.evaluate(expr, prefix + suffix)
              for suffix in (SUFFIX_1, SUFFIX_2) for prefix in (PREFIX_1, PREFIX_2)]
    assert all(value is not None for value in values)
    mixed = (values[0] - values[1] - values[2] + values[3]) % period
    assert mixed != 0
    modular = ModularDiagram(14, period)
    mod_expr = modular.from_integer(diagram, expr)
    assert residual(modular, mod_expr, PREFIX_1).node != residual(modular, mod_expr, PREFIX_2).node
    return {"n": 14, "period": period, "cut": 9,
            "prefixes": [PREFIX_1, PREFIX_2], "suffixes": [SUFFIX_1, SUFFIX_2],
            "distances": values, "mixed_difference_mod_period": mixed,
            "membership_nodes": diagram.stats(membership)["nodes"],
            "integer_nodes": diagram.stats(expr)["nodes"],
            "modular_nodes": modular.stats(mod_expr)["nodes"],
            "same_size_modular_lift": False,
            "subexponential_size_claim": "unresolved"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.certificate)))


if __name__ == "__main__":
    main()
