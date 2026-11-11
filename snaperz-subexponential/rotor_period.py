"""Exact recurrent periods of a fixed-entry, single-exit rotor gadget.

The common-period theorem follows from the closed rotor-walk theorem;
see round48.md. This computes a gadget period, not a Snaperz period.
"""

from fractions import Fraction
from math import lcm


def recurrent_port_rates(graph):
    """Return the exact recurrent mean count of EACH port per invocation.

    Ignore switches unreachable from the entry. All reachable switches
    must have a path to the unique exit -1. Solve (2I-M^T)h=e_start
    over the rationals. Return one Fraction per graph vertex, with zero
    for unreachable vertices. These are recurrent averages, not counts
    in an arbitrary one-shot run or its transient prefix.
    """
    if -2 in graph.even + graph.odd:
        raise ValueError('a single exit labelled -1 is required')
    reachable = set()
    pending = [graph.start]
    while pending:
        v = pending.pop()
        if v < 0 or v in reachable:
            continue
        reachable.add(v)
        pending.extend((graph.even[v], graph.odd[v]))

    reverse = {-1: []}
    for v in reachable:
        reverse.setdefault(graph.even[v], []).append(v)
        reverse.setdefault(graph.odd[v], []).append(v)
    can_exit = set()
    pending = [-1]
    while pending:
        v = pending.pop()
        if v in can_exit:
            continue
        can_exit.add(v)
        pending.extend(reverse.get(v, ()))
    if not reachable <= can_exit:
        raise ValueError('every entry-reachable switch must reach the exit')

    vertices = sorted(reachable)
    index = {v: i for i, v in enumerate(vertices)}
    size = len(vertices)
    matrix = [[Fraction(2 if i == j else 0) for j in range(size)]
              + [Fraction(v == graph.start)] for i, v in enumerate(vertices)]
    for source in vertices:
        for dest in (graph.even[source], graph.odd[source]):
            if dest >= 0:
                matrix[index[dest]][index[source]] -= 1

    for col in range(size):
        pivot = next(row for row in range(col, size) if matrix[row][col])
        matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
        divisor = matrix[col][col]
        matrix[col] = [x / divisor for x in matrix[col]]
        for row in range(size):
            if row == col:
                continue
            factor = matrix[row][col]
            matrix[row] = [x - factor * y
                           for x, y in zip(matrix[row], matrix[col])]
    rates = [Fraction(0)] * len(graph.even)
    for vertex, row in zip(vertices, matrix):
        rates[vertex] = row[-1]
    return tuple(rates)


def recurrent_call_period(graph):
    """Return the common primitive recurrent invocation-boundary period."""
    return lcm(*(rate.denominator for rate in recurrent_port_rates(graph)))


def mass_period_lower_bound(max_mass):
    """Return (lcm(1,...,B), ceil(log2 lcm)) for the reusable interface."""
    if type(max_mass) is not int or max_mass < 1:
        raise ValueError('max_mass must be a positive integer')
    period_multiple = lcm(*range(1, max_mass + 1))
    return period_multiple, (period_multiple - 1).bit_length()


def audit_small_graphs(max_switches=3):
    """Compare the theorem with all boundary cycles of every small graph.

    Entry 0 suffices up to relabelling. Includes self-loops, repeated
    successors, unreachable vertices, and every initial memory mask.
    """
    from itertools import product

    from arrival_threshold import SwitchGraph
    from rotor_pair import invoke

    rows = []
    for n in range(1, max_switches + 1):
        stopping = nonstopping = cycles = masks = 0
        for edges in product(range(-1, n), repeat=2 * n):
            graph = SwitchGraph(edges[:n], edges[n:])
            try:
                expected = recurrent_call_period(graph)
            except ValueError:
                nonstopping += 1
                continue
            stopping += 1
            successor = []
            for phase in range(1 << n):
                sink, after = invoke(graph, phase)
                assert sink == -1
                successor.append(after)
                masks += 1
            finished = set()
            for phase in range(1 << n):
                positions = {}
                while phase not in finished and phase not in positions:
                    positions[phase] = len(positions)
                    phase = successor[phase]
                if phase in positions:
                    observed = len(positions) - positions[phase]
                    assert observed == expected, (graph, expected, observed)
                    cycles += 1
                finished.update(positions)
        rows.append(dict(switches=n, graphs=(n + 1) ** (2 * n),
                         stopping=stopping, nonstopping=nonstopping,
                         memory_masks=masks, recurrent_cycles=cycles))
    return rows


if __name__ == '__main__':
    import json

    print(json.dumps({
        'all_graphs_up_to_three_switches': audit_small_graphs(),
        'mass_bounds': [dict(max_mass=b, required_period_multiple=d,
                             minimum_reachable_switches=bits)
                        for b in (2, 3, 4, 8, 16, 32, 64, 128, 256)
                        for d, bits in [mass_period_lower_bound(b)]],
    }, indent=2))
