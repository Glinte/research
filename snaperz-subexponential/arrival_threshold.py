"""Exact marked-edge counts from an ARRIVAL decision oracle.

The threshold reduction adds a binary counter to one outgoing port. It
does not compile Snaperz into ARRIVAL or implement an ARRIVAL solver.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class SwitchGraph:
    even: tuple[int, ...]
    odd: tuple[int, ...]
    start: int = 0

    def __post_init__(self):
        n = len(self.even)
        if n == 0 or len(self.odd) != n or not 0 <= self.start < n:
            raise ValueError('invalid switch graph dimensions')
        if any(v < -2 or v >= n for v in self.even + self.odd):
            raise ValueError('destinations must be switches or sinks -1/-2')


def with_visit_threshold(graph, vertex, port, threshold):
    """Sink -2 iff the original run uses (vertex, port) at least threshold times.

    Both original sinks become -1. Original runs must terminate. Initially
    every switch takes its even port; bit initialization is encoded by
    exchanging the two outgoing destinations of counter switches.
    """
    n = len(graph.even)
    if (type(vertex) is not int or not 0 <= vertex < n
            or type(port) is not int or port not in (0, 1)
            or type(threshold) is not int or threshold < 1):
        raise ValueError('valid marked port and positive integer threshold required')
    even = [v if v >= 0 else -1 for v in graph.even]
    odd = [v if v >= 0 else -1 for v in graph.odd]
    edges = even if port == 0 else odd
    continuation = edges[vertex]
    bits = (threshold - 1).bit_length()
    edges[vertex] = n if bits else -2
    initial = (1 << bits) - threshold
    for i in range(bits):
        carry = n + i + 1 if i + 1 < bits else -2
        exits = (continuation, carry)
        if (initial >> i) & 1:
            exits = exits[::-1]
        even.append(exits[0])
        odd.append(exits[1])
    return SwitchGraph(tuple(even), tuple(odd), graph.start)


def sink_reachable_part(graph):
    """Meet the all-vertices-can-reach-a-sink promise for a halting run.

    Remove vertices having no directed path to either sink and redirect
    their incoming ports to -1. A terminating run never takes those ports,
    so its trajectory (up to renumbering) and destination are unchanged.
    This is not a termination test: it may change nonterminating runs.
    """
    predecessors = [[] for _ in graph.even]
    good = set()
    for source, ports in enumerate(zip(graph.even, graph.odd)):
        for target in ports:
            if target < 0:
                good.add(source)
            else:
                predecessors[target].append(source)
    pending = list(good)
    while pending:
        for source in predecessors[pending.pop()]:
            if source not in good:
                good.add(source)
                pending.append(source)
    if graph.start not in good:
        raise ValueError('start has no directed path to a sink')
    retained = sorted(good)
    renumber = {vertex: i for i, vertex in enumerate(retained)}

    def destination(vertex):
        return vertex if vertex < 0 else renumber.get(vertex, -1)

    return SwitchGraph(tuple(destination(graph.even[v]) for v in retained),
                       tuple(destination(graph.odd[v]) for v in retained),
                       renumber[graph.start])


def count_port(graph, vertex, port, decides_alarm):
    """Count one port of a terminating run using a supplied decision oracle.

    The callback must return True exactly when its graph reaches sink -2.
    Every query vertex has a directed path to a sink. A simulator callback
    verifies this reduction but gives no speedup.
    """
    n = len(graph.even)
    lower, upper = 0, n * (1 << n)
    while lower < upper:
        middle = (lower + upper + 1) // 2
        query = sink_reachable_part(with_visit_threshold(graph, vertex, port, middle))
        if decides_alarm(query):
            lower = middle
        else:
            upper = middle - 1
    return lower


def run_reference(graph):
    """Small-instance simulator: return (sink or None for a loop, port counts)."""
    phase = 0
    vertex = graph.start
    seen = set()
    counts = [[0, 0] for _ in graph.even]
    while vertex >= 0:
        state = (vertex, phase)
        if state in seen:
            return None, counts
        seen.add(state)
        port = (phase >> vertex) & 1
        counts[vertex][port] += 1
        phase ^= 1 << vertex
        vertex = (graph.odd if port else graph.even)[vertex]
    return vertex, counts
