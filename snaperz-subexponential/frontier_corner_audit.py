"""Independent mass-64 orbit census for the complete Q counter."""

from collections import Counter

from five_cell_audit import reference_sweep
from frontier_corners import BOUND, FIELDS, coordinates, count, physical


def literal_cycle(point, work):
    x = root = physical(point)
    totals = dict.fromkeys(FIELDS, 0)
    phases = set()
    while True:
        totals["terminal_visits"] += int(x[-1] == 1)
        x = reference_sweep(x, work)
        totals["elapsed"] += 1
        totals["head_one_returns"] += int(x[0] == 1)
        if x[0] == x[1] == x[3] == x[6] == 1 and x[2] > 0:
            q = coordinates(x)
            totals["boundary_returns"] += 1
            totals["sigma_visits"] += int(min(q) < BOUND)
            phases.add(q)
        if x == root:
            return phases, totals


def census(mass=64):
    left = {(b, a, mass-4-b-a) for b in range(1, mass-3) for a in range(mass-3-b)}
    stats, work = Counter(), Counter()
    while left:
        phases, totals = literal_cycle(min(left), work)
        if not phases <= left or len(phases) != totals["boundary_returns"]:
            raise AssertionError("ordinary cycles overlap")
        left -= phases
        stats["cycles"] += 1
        stats["max_period"] = max(stats["max_period"], totals["elapsed"])
        for point in sorted(phases):
            expected = dict(event="cycle", endpoint=physical(point), **totals)
            operations = Counter()
            if count(*point, operations) != expected:
                raise AssertionError(("incorrect period or weights", point))
            stats["queries"] += 1
            stats["max_corners"] = max(stats["max_corners"], operations["corner_queries"])
    return dict(stats + work)


if __name__ == "__main__":
    print(census())
