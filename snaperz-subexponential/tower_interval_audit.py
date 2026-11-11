"""Finite verification of the all-order theorem; construction cost is explicit."""

import argparse
import json
from random import Random

from snaperz import catalan_number, states
from test_tower_interval_obstruction import randomized_orders
from tower_interval_obstruction import (affine_order_bound, arbitrary_order_bound,
    audit_order, tower_encode, tower_rank)


def audit():
    rows = []
    rng = Random(76101)
    for width in range(4, 11):
        bases = sorted(states(width-2), key=tower_rank)
        rows.append({"order": "natural", **audit_order(bases)})
        inner = {base: tuple(reversed(range(base[0]+1))) for base in bases}
        middle = [tower_encode(base, u) for base in bases for u in inner[base]]
        outer = {state: tuple(reversed(range(state[0]+1))) for state in middle}
        rows.append({"order": "reversed_at_both_levels", **audit_order(list(reversed(bases)), inner, outer)})
        for trial in range(5):
            ordered, inner, outer = randomized_orders(bases, rng)
            rows.append({"order": "independent_random_permutations", "trial": trial,
                         **audit_order(ordered, inner, outer)})
    bounds = []
    for width in (6, 8, 10, 16, 32, 64, 128):
        row = {"width": width, "catalan_domain": catalan_number(width),
               "isometry": arbitrary_order_bound(width)}
        if width >= 8:
            row["affine"] = affine_order_bound(width)
        bounds.append(row)
    return {"scope": "the theorem covers every base and local phase ordering; sampled orders only audit it",
            "seed": 76101, "orders_checked": len(rows),
            "total_domain_states_enumerated": sum(row["states_enumerated"] for row in rows),
            "rows": rows, "proved_bounds": bounds}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    result = audit()
    with open(args.output, "w") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(json.dumps({key: result[key] for key in ("orders_checked", "total_domain_states_enumerated")}))
    for row in result["rows"]:
        if row["order"] == "natural":
            print(json.dumps(row, sort_keys=True))
