"""Fixed-period counting with the erodibility promise enforced spatially.

The temporal graph is exponential in the supplied period. No canonical
period is inferred from these counts. A finite reverse closure can certify
all widths; exhausting its explicit budget does not certify finiteness.
"""

from collections import defaultdict, deque

from short_cycle_count import transfer_graph


def erodible_fixed_counts(max_width, period):
    """Count erodible states fixed by A**period at every width up to a cap."""
    if type(max_width) is not int or max_width < 0:
        raise ValueError("nonnegative integer maximum width required")
    rows, accepting, _ = transfer_graph(period)
    current = {(0, 0): 1}
    counts = [1]  # Empty state.
    for _ in range(max_width):
        following = defaultdict(int)
        for (source, height), number in current.items():
            for target, increment, multiplicity in rows[source]:
                point = target, height + increment
                if point[1] >= 0 and point != (0, 0):
                    following[point] += number * multiplicity
        current = following
        counts.append(sum(current.get((target, 0), 0) for target in accepting))
    return counts


def core_refined_counts(max_width, period):
    """Return fixed-state counts separated by eventual surviving width.

    Row n, column k counts states of width n whose erasure core has width k.
    This is a convolution of shielded-prefix counts and erodible-tail counts.
    """
    if type(max_width) is not int or max_width < 0:
        raise ValueError("nonnegative integer maximum width required")
    rows, _, _ = transfer_graph(period)
    current = {(0, 0): 1}
    shielded = [1]
    for _ in range(max_width):
        following = defaultdict(int)
        for (source, height), number in current.items():
            for target, increment, multiplicity in rows[source]:
                next_height = height + increment
                if next_height >= 0:
                    following[target, next_height] += number * multiplicity
        current = following
        shielded.append(current.get((0, 0), 0))
    erodible = erodible_fixed_counts(max_width, period)
    return [[shielded[k] * erodible[n-k] for k in range(n+1)]
            for n in range(max_width+1)]


def all_width_certificate(period, max_configurations=100000):
    """Try to certify a finite polynomial, or infinitely many widths.

    Reverse-search all configurations that can reach a nonempty erodible
    acceptance, stopping predecessor expansion at the initial boundary.
    A completed closure contains every possible successful path, at every
    width. Its forward-reachable part is either a DAG (a finite polynomial)
    or has a pumpable directed cycle (infinitely many accepted widths).

    The cap applies to reverse configurations, not to construction of the
    existing temporal graph. Its entire construction is still charged.
    """
    if type(max_configurations) is not int or max_configurations < 1:
        raise ValueError("positive integer configuration budget required")
    rows, accepting, _ = transfer_graph(period)
    reverse = [[] for _ in rows]
    for source, row in enumerate(rows):
        for target, increment, multiplicity in row:
            reverse[target].append((source, increment, multiplicity))
    initial = (0, 0)
    ends = {(target, 0) for target in accepting if target != 0}
    work = {"temporal_frontiers": len(rows),
            "temporal_transitions": sum(map(len, rows)),
            "reverse_predecessor_checks": 0,
            "forward_transition_checks": 0,
            "coefficient_updates": 0}
    base = {"period_divisor": period, "configuration_cap": max_configurations,
            "work": work}
    if len(ends) > max_configurations:
        return {**base, "status": "configuration_budget"}
    backward = set(ends)
    pending = deque(sorted(ends))
    while pending:
        target, height = pending.popleft()
        if (target, height) == initial:
            continue
        for source, increment, _ in reverse[target]:
            work["reverse_predecessor_checks"] += 1
            point = source, height-increment
            if point[1] < 0 or point in backward:
                continue
            if len(backward) == max_configurations:
                return {**base, "status": "configuration_budget",
                        "reverse_configurations": len(backward)}
            backward.add(point)
            pending.append(point)

    # This graph contains only successful paths. All edges add one cell.
    adjacency = {}
    pending = deque([initial])
    forward = {initial}
    while pending:
        point = pending.popleft()
        source, height = point
        row = []
        for target, increment, multiplicity in rows[source]:
            work["forward_transition_checks"] += 1
            following = target, height+increment
            if following == initial or following not in backward:
                continue
            row.append((following, multiplicity))
            if following not in forward:
                forward.add(following)
                pending.append(following)
        adjacency[point] = row

    indegree = {point: 0 for point in forward}
    for row in adjacency.values():
        for point, _ in row:
            indegree[point] += 1
    ready = deque(point for point in forward if indegree[point] == 0)
    ordered = 0
    while ready:
        point = ready.popleft()
        ordered += 1
        for following, _ in adjacency[point]:
            indegree[following] -= 1
            if indegree[following] == 0:
                ready.append(following)
    summary = {**base, "reverse_configurations": len(backward),
               "maximum_reverse_height": max((h for _, h in backward), default=0),
               "successful_configurations": len(forward),
               "successful_edges": sum(map(len, adjacency.values()))}
    if ordered != len(forward):
        return {**summary, "status": "infinitely_many_widths"}

    current = {initial: 1}
    coefficients = [1]
    while current:
        following = defaultdict(int)
        for point, number in current.items():
            for target, multiplicity in adjacency[point]:
                work["coefficient_updates"] += 1
                following[target] += number*multiplicity
        current = following
        coefficients.append(sum(number for point, number in current.items()
                                if point in ends))
    while len(coefficients) > 1 and coefficients[-1] == 0:
        coefficients.pop()
    return {**summary, "status": "finite_polynomial",
            "maximum_width": len(coefficients)-1,
            "coefficients": coefficients}


if __name__ == "__main__":
    import argparse
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("period", type=int)
    parser.add_argument("--configuration-cap", type=int, default=100000)
    args = parser.parse_args()
    print(json.dumps(all_width_certificate(args.period, args.configuration_cap),
                     indent=2))
