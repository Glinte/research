"""Complete binary-mass period counter for Q(b,a,c)=(1,1,b,1,a,c,1).

Use count(b,a,c). Running this file checks the whole unbounded corner
partition, independently of any particular query. See frontier-corners.md.
"""

from collections import Counter
from functools import cache
from itertools import product

from frontier_affine import Linear, Refine, flat_path, linear_row
from frontier_nested import literal_q, nested_path
from seven_boundary_corner_counter import BOUND, CORNER_BOUND, checked_point, is_corner
from seven_boundary_interval import FIELDS, count_until_corner, physical
from seven_prefix_four_interval import count as prefix_count


def insert_free(row, x):
    return tuple(x if v is None else v for v in row)


@cache
def plan(row, modulus, residue):
    """Compile one node. An integer result requests a residue split."""
    if row == (None, 3, 8) and modulus == 12 and residue in (7, 11):
        return nested_path(residue-7)
    b, a, c = insert_free(row, Linear(modulus, residue))
    try:
        return flat_path(linear_row(1, b, 1, a, c, 1))
    except Refine as e:
        factor, = e.args
        if factor < 2 or modulus*factor > 132:
            raise AssertionError("unexpected residue split")
        return factor


def first_q(point, work=None):
    """First positive Q return of a threshold-18 corner with b>=2."""
    point = checked_point(point)
    if point[0] < 2 or not is_corner(point):
        raise ValueError("the corner algorithm requires b>=2 and two parameters below 18")
    work = Counter() if work is None else work
    work["corner_queries"] += 1
    s = max(point)
    if s >= BOUND:
        row = tuple(None if x == s else x for x in point)
        modulus = 1
        while True:
            work["ray_nodes"] += 1
            t, residue = divmod(s, modulus)
            path = plan(row, modulus, residue)
            if isinstance(path, int):
                modulus *= path
                continue
            if t >= path.lower:
                work["nested_queries" if path.origin else "flat_queries"] += 1
                return path.evaluate(t)
            break
    if s > 36:
        raise AssertionError("outside the bounded complement of the rays")
    work["bounded_queries"] += 1
    return literal_q(*point)


def coordinates(x):
    return x[2], x[4], x[5]


def count(b, a, c, work=None):
    """Primitive ordinary period and four weights for every b>=1, a,c>=0."""
    source = checked_point((b, a, c))
    work = Counter() if work is None else work
    if b == 1:
        return prefix_count(a, c, 1, work)
    point = source
    if not is_corner(point):
        entrance = count_until_corner(*point, work, bound=BOUND)
        if entrance["event"] == "cycle":
            return entrance
        # The entrance belongs to the same cycle. Count from the corner.
        point = coordinates(entrance["endpoint"])
    root, seen = point, set()
    totals = dict.fromkeys(FIELDS, 0)
    while point not in seen:
        if len(seen) >= CORNER_BOUND:
            raise AssertionError("fixed-mass corner bound exceeded")
        seen.add(point)
        z, weights = first_q(point, work)
        point = coordinates((1,) + z)
        for field, value in zip(FIELDS, weights+(1, int(min(point) < BOUND))):
            totals[field] += value
        if not is_corner(point):
            passage = count_until_corner(*point, work, bound=BOUND)
            if passage["event"] != "exit":
                raise AssertionError("a corner entered a disjoint cycle")
            point = coordinates(passage["endpoint"])
            for field in FIELDS:
                totals[field] += passage[field]
    if point != root:
        raise AssertionError("the corner map failed injectivity")
    return dict(event="cycle", endpoint=physical(source), **totals)


def rays(row, modulus=1, residue=0):
    path = plan(row, modulus, residue)
    if isinstance(path, int):
        for i in range(path):
            yield from rays(row, modulus*path, residue+modulus*i)
    else:
        yield modulus, residue, path


def audit():
    """Exhaust all adaptive congruence trees and verify the exception bound."""
    stats = Counter()
    for i, a, c in product(range(3), range(BOUND), range(BOUND)):
        row = (a, c)[:i] + (None,) + (a, c)[i:]
        if i and a < 2:
            continue
        stats["trees"] += 1
        for modulus, residue, path in rays(row):
            maximum = modulus*(path.lower-1)+residue
            if maximum > 36:
                raise AssertionError("uncertified ray beyond 36")
            kind = "nested" if path.origin else "flat"
            stats[kind+"_rays"] += 1
            stats[kind+"_max_steps"] = max(stats[kind+"_max_steps"], path.steps)
            stats["max_modulus"] = max(stats["max_modulus"], modulus)
            stats["max_exception"] = max(stats["max_exception"], maximum)
            stats["exceptions"] += sum(modulus*t+residue >= BOUND for t in range(path.lower))
    return dict(stats)


if __name__ == "__main__":
    print(audit())
