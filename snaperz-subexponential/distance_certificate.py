"""Serialize and independently verify a locally generated distance certificate."""

import argparse
import json
from pathlib import Path

from distance_diagram import DistanceDiagram, Expr
from snaperz import height


def save(path, diagram, expr, period, midpoint):
    nodes = [{"id": node, "level": diagram.nodes[node][0], "edges": diagram.nodes[node][1]}
             for node in sorted(diagram.reachable(expr))]
    data = {"version": 1, "n": diagram.n, "order": diagram.order,
            "period": period, "midpoint": midpoint,
            "root": [expr.offset, expr.node], "nodes": nodes}
    Path(path).write_text(json.dumps(data, separators=(",", ":")) + "\n")


def load(path):
    data = json.loads(Path(path).read_text())
    if data["version"] != 1:
        raise ValueError("unknown certificate format")
    n = data["n"]
    diagram = DistanceDiagram(n, data["order"])
    remap = {0: Expr(0, 0)}
    levels = {0: n}
    for record in sorted(data["nodes"], key=lambda r: r["level"], reverse=True):
        old, level = record["id"], record["level"]
        if type(old) is not int or old <= 0 or old in remap or not 0 <= level < n:
            raise ValueError("invalid node id or level")
        branches = {}
        for value, weight, child in record["edges"]:
            if (type(value) is not int or value < 0 or type(weight) is not int or weight < 0
                    or value in branches or child not in remap or levels[child] != level + 1):
                raise ValueError("invalid edge")
            branches[value] = diagram.shift(remap[child], weight)
        expr = diagram.make(level, branches)
        if expr.offset != 0:
            raise ValueError("node is not minimum-normalized")
        remap[old], levels[old] = expr, level
    offset, node = data["root"]
    if type(offset) is not int or node not in remap or levels[node] != 0:
        raise ValueError("invalid root")
    period, midpoint = data["period"], data["midpoint"]
    if type(period) is not int or period < 1:
        raise ValueError("invalid period")
    if midpoint is not None and (len(midpoint) != n or any(type(a) is not int or a < 0 for a in midpoint)):
        raise ValueError("invalid midpoint")
    return diagram, diagram.shift(remap[node], offset), period, midpoint


def verify_file(path):
    diagram, expr, period, midpoint = load(path)
    if not diagram.verify(expr, period, midpoint):
        raise ValueError("countdown identity or midpoint witness failed")
    epsilon = int(period % 2 == 0 and height(midpoint) == 1)
    return {"n": diagram.n, "verified": True, "period": period, "epsilon": epsilon,
            "pulses": (1 + epsilon) * period - diagram.n + 1}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify_file(args.certificate)))


if __name__ == "__main__":
    main()
