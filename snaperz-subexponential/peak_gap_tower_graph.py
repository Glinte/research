"""Analyze the closed terminal graph emitted by peak_gap_tower_graph.cpp."""

from collections import defaultdict
from dataclasses import dataclass
from functools import cache
from math import lcm
from subprocess import check_output


@dataclass(frozen=True)
class Edge:
    w: str
    k: int
    q: int
    rank: int
    shift: int
    output: str

    def period(self, lower):
        return lcm(lower, self.q*len(self.w))

    def label(self):
        return self.k, self.rank, self.shift


def sink(w):
    return "010" in 3*w


def generate(program, k):
    graph = defaultdict(list)
    for line in check_output([program, str(k)], text=True).splitlines():
        w, size, q, rank, shift, v = line.split()
        graph[w].append(Edge(w, int(size), int(q), int(rank), int(shift), v))
    return graph


def reachable(graph, k):
    """The generator for K also contains complete data for every k <= K."""
    rows, queue, seen = {}, ["1"], {"1"}
    for w in queue:
        rows[w] = tuple(e for e in graph.get(w, ()) if e.k <= k)
        for e in rows[w]:
            if not sink(e.output) and e.output not in seen:
                seen.add(e.output)
                queue.append(e.output)
    return rows


def cyclic_edges(rows):
    """An edge belongs to a cycle iff its end can reach its start."""
    def can_reach(v, w):
        queue, seen = [v], {v}
        for u in queue:
            if u == w:
                return True
            for e in rows[u]:
                if e.output in rows and e.output not in seen:
                    seen.add(e.output)
                    queue.append(e.output)
        return False

    return tuple(e for w, row in rows.items() for e in row
                 if e.output in rows and can_reach(e.output, w))


def longest(rows):
    """Only for acyclic graphs."""
    @cache
    def visit(w):
        best = (0, ())
        for e in rows.get(w, ()):
            n, path = visit(e.output)
            if n+e.k > best[0]:
                best = (n+e.k, (e,) + path)
        return best

    n, path = visit("1")
    return n+1, path


def periods(rows):
    """Follow all distinct primitive state periods at each driver."""
    queue = [("1", 1)]
    paths = {("1", 1): ()}
    best = (1, ())
    for w, p in queue:
        for e in rows[w]:
            r = e.period(p)
            if r > best[0]:
                best = (r, paths[w, p] + (e,))
            if e.output in rows and (e.output, r) not in paths:
                paths[e.output, r] = paths[w, p] + (e,)
                queue.append((e.output, r))
    return len(paths), best


@dataclass
class Report:
    k: int
    vertices: int
    edges: int
    continuing: int
    decorated: int
    recurrent: tuple
    width: int | None
    period: int
    width_path: tuple
    period_path: tuple

    def counts(self):
        return (self.k, self.vertices, self.edges, self.continuing, self.decorated,
                len(self.recurrent), self.width, self.period)


def analyze(graph, k):
    rows = reachable(graph, k)
    loops = cyclic_edges(rows)
    width, witness = (None, ()) if loops else longest(rows)
    decorated, (period, path) = periods(rows)
    edges = [e for row in rows.values() for e in row]
    continuing = sum(e.output in rows for e in edges)
    return Report(k, len(rows), len(edges), continuing, decorated, loops,
                  width, period, witness, path)


def spectra(graph, bound, start="1"):
    """Possible (driver, primitive period) pairs by added width."""
    layers = [set() for _ in range(bound+1)]
    layers[0].add((start, len(start)))
    for n, layer in enumerate(layers):
        for w, p in layer:
            for e in graph.get(w, ()):
                if n+e.k <= bound:
                    layers[n+e.k].add((e.output, e.period(p)))
    return layers


def verify_eleven(graph):
    """Finite recurrence certificate, including terminal words that stop."""
    layers = [set()] + spectra(graph, 322)
    for n in range(103, 114):
        if layers[n] != layers[n+209]:
            raise ValueError("the width recurrence failed")
    hidden, peak = set(), set()
    for n, layer in enumerate(layers[1:], 1):
        if not layer or len({w for w, p in layer}) != len(layer):
            raise ValueError("empty width or ambiguous period")
        for w, p in layer:
            if len(w) != p:
                hidden.add(n)
            if p == 9760:
                peak.add(n)
    if max(hidden) != 75 or peak != {94, 95}:
        raise ValueError("unexpected exceptional widths")
    h = "0"*7 + "1"*15 + "0"*7 + "1"*151
    exits = spectra(graph, 28, h)
    if {n % 19 for n, row in enumerate(exits) if row} != set(range(19)):
        raise ValueError("missing exit residue")
    return layers


def main(program, bound=11):
    graph = generate(program, bound)
    print("K drivers edges continuing decorated loops width period")
    for k in range(1, bound+1):
        report = analyze(graph, k)
        print(*report.counts())
    if bound == 11:
        verify_eleven(graph)
    for e in report.recurrent:
        print("loop", len(e.w), len(e.output), e.label())
    print("peak", *(e.label() for e in report.period_path))


if __name__ == "__main__":
    import sys
    main(sys.argv[1], *map(int, sys.argv[2:]))
