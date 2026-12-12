"""Erasure weights and exact duration spectrum at ordinary period 26."""

from collections import Counter
from dataclasses import dataclass

from particle_arch import Graph, heights

# First and last attainable durations at n >= 118 are
# 77*(n//24) + LOW[n%24] and 4*n + HIGH[n%52].
LOW = (-24, -22, -24, -12, -10, -2, -14, -12, -3, -1, 1, 3,
       10, 10, 19, 19, 24, 64, 53, 53, 41, 46, 45, 65)
HIGH = (-4, -5, -6, 1, -1, -22, -10, -15, 11, -10, -1, -9, -2,
        -16, -7, 3, 1, -20, -12, -23, -14, -8, 0, -17, -2, -11,
        -12, -5, 2, 1, 0, -16, 5, -16, -4, -15, 5, -9, 5, -3,
        -3, -26, -1, 9, 7, -14, -6, -23, -8, -17, 1, -11)


def intervals(n):
    """The entire spectrum for n >= 118, as closed intervals."""
    if type(n) is not int or n < 118:
        raise ValueError("use direct transfer for widths below 118")
    lo = 77*(n//24) + LOW[n % 24]
    hi = 4*n + HIGH[n % 52]
    if n % 52 == 43:
        return ((lo, hi-38), (hi-25, hi))
    return ((lo, hi),)


def within(lo, hi):
    return ((1 << (hi-lo+1))-1) << lo


@dataclass
class Inventory:
    graph: Graph
    profiles: tuple
    rows: tuple
    terminal: frozenset

    @classmethod
    def build(cls, graph):
        """Check that the erasure clock, up to its maximum, is vertex-local."""
        p = graph.p
        if p != 26:
            raise ValueError("expected period 26")
        waits = []
        for w in graph.words:
            h = heights(w)
            waits.append(tuple(next(d for d in range(1, p+1) if h[(t+d) % p] == 1)
                               for t in range(p)))
        rows = [None]*len(graph.words)
        seen = {0: (0,)*p}
        queue = [0]
        for i in queue:
            row = []
            for j, d in graph.rows[i]:
                values = tuple(a + seen[i][(t+a-d) % p]
                               for t, a in enumerate(waits[j]))
                advance = max(values)
                profile = tuple(x-advance for x in values)
                if j not in seen:
                    seen[j] = profile
                    queue.append(j)
                if seen[j] != profile or advance <= 0:
                    raise ValueError("inconsistent clock profiles")
                row.append((j, advance))
            rows[i] = tuple(row)
        profiles = tuple(seen[i] for i in range(len(rows)))
        terminal = frozenset(i for i, w in enumerate(graph.words)
                             if "J" not in w and len(set(profiles[i])) == p)
        return cls(graph, profiles, tuple(rows), terminal)

    def loops(self):
        """Enumerate simple cycles once each, retaining edge multiplicity."""
        (s, _), = self.graph.cycles

        def walk(path, weight):
            for j, delta in self.rows[path[-1]]:
                if j == path[0]:
                    yield frozenset(path), weight + delta
                elif j in s and j > path[0] and j not in path:
                    yield from walk(path + (j,), weight + delta)

        for i in sorted(s):
            yield from walk((i,), 0)

    def maximum_counts(self, n):
        """Primitive cycles by maximum erasure time, for widths 1 through n."""
        layer = {(0, 1): 1}
        for _ in range(n):
            new, out = Counter(), Counter()
            for (i, weight), count in layer.items():
                if i in self.terminal:
                    out[weight] += count
                for j, d in self.rows[i]:
                    new[j, weight+d] += count
            if any(k % 26 for k in out.values()):
                raise ValueError("incomplete cycles")
            yield {w: k//26 for w, k in out.items()}
            layer = new

    def layers(self, n):
        """Each bit m denotes m = maximum + j for some 0 <= j <= 25."""
        layer = [0]*len(self.rows)
        layer[0] = within(1, 26)
        for _ in range(n):
            out = 0
            for i in self.terminal:
                out |= layer[i]
            yield layer, out >> 25
            new = [0]*len(layer)
            for i, mask in enumerate(layer):
                for j, delta in self.rows[i]:
                    new[j] |= mask << delta
            layer = new

    def check_recurrence(self):
        """Finite induction certificate for every width from 118 on."""
        history = {}
        for n, (layer, values) in enumerate(self.layers(485), 1):
            if n >= 118 and values != sum(within(a, b) for a, b in intervals(n)):
                raise ValueError(f"mismatch at width {n}")
            if n == 485:
                check = [(x << 77) | (y << 208)
                         for x, y in zip(history[n-24], history[n-52])]
                if check != layer:
                    raise ValueError("layer recurrence failed")
            history[n] = layer
            history.pop(n-52, None)
        for n in range(486, 486+312):
            lo, hi = intervals(n)[0][0], intervals(n)[-1][-1]
            first_hi = intervals(n-24)[-1][-1] + 77
            second_lo = intervals(n-52)[0][0] + 208
            if (first_hi > hi or second_lo < lo or first_hi-second_lo < 38
                    or (n % 52 == 43 and first_hi > hi-38)):
                raise ValueError("the two intervals do not overlap as required")
            expected = sum(within(a, b) for a, b in intervals(n))
            first = sum(within(a+77, b+77) for a, b in intervals(n-24))
            second = sum(within(a+208, b+208) for a, b in intervals(n-52))
            if first | second != expected:
                raise ValueError("interval recurrence failed")
