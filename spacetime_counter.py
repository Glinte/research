"""Exact canonical pulse counting by memoized, overlapping space-time blocks.

This is an implemented algorithm, not a proved subexponential algorithm.
Its cost depends on the number of distinct block queries. A supplied cache
budget raises BudgetExceeded; it never substitutes an estimated count.
"""

from collections import Counter
from dataclasses import dataclass


WALL = -1


def gate(a, b):
    if a == WALL or b == WALL or a == 0:
        return a, b
    return (b + 1, 0) if a == 1 else (a - 1, b + 1)


def inverse_gate(a, b):
    if a == 0:
        return a, b
    return (1, a - 1) if b == 0 else (a + 1, b - 1)


def sink_schedule(n):
    """End-to-front gate rotations taking 0,1,... to even, then odd."""
    return tuple(i for cutoff in range(2, n - 1, 2)
                 for i in range(n - 2, cutoff - 1, -1))


def conjugate(x, inverse=False):
    """H A H^-1 = B. H and H^-1 both fix R_n."""
    x = list(x)
    schedule = sink_schedule(len(x))
    if inverse:
        schedule = reversed(schedule)
    operation = gate if inverse else inverse_gate
    for i in schedule:
        x[i], x[i + 1] = operation(x[i], x[i + 1])
    return tuple(x)


def parallel_sweep(x):
    x = list(x)
    for parity in (0, 1):
        for i in range(parity, len(x) - 1, 2):
            x[i], x[i + 1] = gate(x[i], x[i + 1])
    return tuple(x)


@dataclass(frozen=True, slots=True)
class Node:
    level: int
    left: int
    right: int
    state: tuple | None
    marked: bool
    mass: int


@dataclass(frozen=True, slots=True)
class Summary:
    output: int
    visits: int
    hits: tuple[int, ...]  # At most the first two offsets, in [0, 2**k).


class BudgetExceeded(RuntimeError):
    pass


class SpacetimeCounter:
    def __init__(self, n, max_queries=None):
        if type(n) is not int or n < 1:
            raise ValueError("a positive integer length is required")
        if max_queries is not None and max_queries < 1:
            raise ValueError("a positive query budget is required")
        self.n = n
        self.max_queries = max_queries
        self.nodes = []
        self.leaves = {}
        self.pairs = {}
        self.cache = {}
        self.misses = 0
        self.hits = 0
        self.by_exponent = Counter()
        self.wall_nodes = [self.leaf((WALL, WALL, False))]

    def leaf(self, state):
        found = self.leaves.get(state)
        if found is not None:
            return found
        a, b, marked = state
        found = len(self.nodes)
        self.nodes.append(Node(0, -1, -1, state, marked,
                               max(a, 0) + max(b, 0)))
        self.leaves[state] = found
        return found

    def join(self, left, right):
        key = left, right
        found = self.pairs.get(key)
        if found is not None:
            return found
        a, b = self.nodes[left], self.nodes[right]
        assert a.level == b.level
        assert not (a.marked and b.marked), "only one marked site is permitted"
        found = len(self.nodes)
        self.nodes.append(Node(a.level + 1, left, right, None,
                               a.marked or b.marked, a.mass + b.mass))
        self.pairs[key] = found
        return found

    def wall(self, level):
        while len(self.wall_nodes) <= level:
            last = self.wall_nodes[-1]
            self.wall_nodes.append(self.join(last, last))
        return self.wall_nodes[level]

    def middle(self, node):
        a = self.nodes[node]
        return self.join(self.nodes[a.left].right, self.nodes[a.right].left)

    def pack(self, x, exponent):
        """Center on block coordinate zero, with the finite line in [0,m)."""
        if len(x) != self.n or any(type(a) is not int or a < 0 for a in x):
            raise ValueError("incorrect finite state")
        if sum(x) != self.n:
            raise ValueError("mass must equal the configured length")
        m = (self.n + 1) // 2
        level = max(exponent + 2, (4 * m - 1).bit_length())

        def build(lo, depth):
            if lo >= m or lo + (1 << depth) <= 0:
                return self.wall(depth)
            if depth == 0:
                j = 2 * lo
                return self.leaf((x[j], x[j + 1] if j + 1 < self.n else WALL,
                                  lo == 0))
            half = 1 << (depth - 1)
            return self.join(build(lo, depth - 1), build(lo + half, depth - 1))

        return build(-(1 << (level - 1)), level)

    def unpack(self, node):
        m = (self.n + 1) // 2
        out = []

        def read(node_id, lo):
            a = self.nodes[node_id]
            if lo >= m or lo + (1 << a.level) <= 0:
                return
            if a.level == 0:
                out.extend(a.state[:2])
            else:
                read(a.left, lo)
                read(a.right, lo + (1 << (a.level - 1)))

        read(node, -(1 << (self.nodes[node].level - 1)))
        assert len(out) == 2 * m
        if self.n % 2:
            assert out.pop() == WALL
        assert all(a >= 0 for a in out) and sum(out) == self.n
        return tuple(out)

    def local(self, left, center, right):
        """One B sweep is a radius-one rule on pairs of original cells."""
        l, c, r = (self.nodes[i].state for i in (left, center, right))
        le, ce, re = gate(*l[:2]), gate(*c[:2]), gate(*r[:2])
        _, a = gate(le[1], ce[0])
        b, _ = gate(ce[1], re[0])
        return self.leaf((a, b, c[2]))

    def observe(self, node):
        a = self.nodes[node]
        return int(a.marked and a.state[0] == self.n)

    @staticmethod
    def combine(observations):
        visits = 0
        hits = []
        for summary, offset in observations:
            visits += summary.visits
            hits.extend(t + offset for t in summary.hits)
        return visits, tuple(sorted(hits)[:2])

    def jump(self, node, exponent):
        """Return the middle half after 2**exponent complete B sweeps.

        Observations cover that middle half during [0, 2**exponent),
        at sweep boundaries. Inputs have at most one stationary marker.
        """
        a = self.nodes[node]
        if not 0 <= exponent <= a.level - 2:
            raise ValueError("the light cone does not fit the input block")
        key = node, exponent
        cached = self.cache.get(key)
        if cached is not None:
            self.hits += 1
            return cached
        if self.max_queries is not None and self.misses >= self.max_queries:
            raise BudgetExceeded(f"reached {self.max_queries} distinct block queries")
        self.misses += 1
        self.by_exponent[exponent] += 1
        middle = self.middle(node)
        marked = self.nodes[middle].marked

        if a.mass == 0:
            answer = Summary(middle, 0, ())
        elif a.level == 2:
            l, r = self.nodes[a.left], self.nodes[a.right]
            output = self.join(self.local(l.left, l.right, r.left),
                               self.local(l.right, r.left, r.right))
            visits = self.observe(l.right) + self.observe(r.left)
            answer = Summary(output, visits, (0,) if visits else ())
        elif exponent == a.level - 2:
            # Two half-time stages. The three first-stage outputs are
            # disjoint; the two second-stage outputs form the middle half.
            first = [self.jump(i, exponent - 1) for i in (a.left, middle, a.right)]
            second = [self.jump(self.join(first[j].output, first[j + 1].output),
                                exponent - 1) for j in (0, 1)]
            output = self.join(second[0].output, second[1].output)
            observations = ([(s, 0) for s in first]
                            + [(s, 1 << (exponent - 1)) for s in second])
            visits, hits = self.combine(observations) if marked else (0, ())
            answer = Summary(output, visits, hits)
        else:
            # A shorter horizon needs one stage, with its outer outputs
            # cropped. Marker uniqueness makes the observation crop exact.
            parts = [self.jump(i, exponent) for i in (a.left, middle, a.right)]
            l, c, r = (self.nodes[s.output] for s in parts)
            output = self.join(self.join(l.right, c.left), self.join(c.right, r.left))
            visits, hits = self.combine([(s, 0) for s in parts]) if marked else (0, ())
            answer = Summary(output, visits, hits)
        self.cache[key] = answer
        return answer

    def power(self, x, exponent):
        return self.jump(self.pack(x, exponent), exponent)

    def advance(self, x, steps):
        if type(steps) is not int or steps < 0:
            raise ValueError("a nonnegative integer time is required")
        x = tuple(x)
        for exponent in range(steps.bit_length() - 1, -1, -1):
            if steps & (1 << exponent):
                x = self.unpack(self.power(x, exponent).output)
        return x

    def statistics(self):
        return {"queries": self.misses, "cache_hits": self.hits,
                "nodes": len(self.nodes), "cached_queries": len(self.cache),
                "queries_by_exponent": dict(sorted(self.by_exponent.items()))}

    def count(self, progress=None):
        root = (self.n,) + (0,) * (self.n - 1)
        for exponent in range(2 * self.n + 1):
            summary = self.power(root, exponent)
            if progress is not None:
                progress(exponent, summary, self.statistics())
            if len(summary.hits) == 2:
                assert summary.hits[0] == 0
                period = summary.hits[1]
                assert summary.visits == 1 + ((1 << exponent) - 1) // period
                period_queries = self.misses
                epsilon = 0
                if period % 2 == 0:
                    midpoint = conjugate(self.advance(root, period // 2), inverse=True)
                    epsilon = int(midpoint[-1] > 0)
                return {"period": period, "epsilon": epsilon,
                        "pulses": (1 + epsilon) * period - self.n + 1,
                        "period_queries": period_queries,
                        "statistics": self.statistics()}
        raise AssertionError("the Catalan period bound was exceeded")
