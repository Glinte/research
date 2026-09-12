"""Exact point lookup in integer guard boxes, using coordinate bitsets.

Each bit identifies one inserted box. Intersect the coordinate postings to
find all matching boxes, and return the most recently inserted match. Python
big-integer operations are not constant time: their cost grows with the number
of inserted boxes. This is a bounded practical index, not a new complexity
bound for Snaperz counting.
"""


class GuardIndex:
    def __init__(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive integer dimension required")
        self.n = n
        self.nodes = []
        self.postings = [[0] * (n + 1) for _ in range(n)]
        self.wildcards = [0] * n
        self.widths = [0] * n
        self.order = list(range(n))
        self.posting_updates = 0
        self.queries = 0
        self.coordinate_probes = 0

    def add(self, node, lower, upper):
        if (len(lower) != self.n or len(upper) != self.n
                or any(type(lo) is not int or type(hi) is not int
                       or not 0 <= lo <= hi <= self.n
                       for lo, hi in zip(lower, upper))):
            raise ValueError("index requires a nonempty box in {0,...,n}^n")
        bit = 1 << len(self.nodes)
        self.nodes.append(node)
        for i, (lo, hi) in enumerate(zip(lower, upper)):
            self.widths[i] += hi - lo + 1
            if lo == 0 and hi == self.n:
                self.wildcards[i] |= bit
                self.posting_updates += 1
            else:
                for value in range(lo, hi + 1):
                    self.postings[i][value] |= bit
                    self.posting_updates += 1
        size = len(self.nodes)
        if size & (size - 1) == 0:
            # Reorder only at powers of two; this changes query cost, not results.
            self.order.sort(key=lambda i: (self.widths[i], i))

    def find(self, state):
        if len(state) != self.n or any(type(v) is not int or not 0 <= v <= self.n
                                       for v in state):
            raise ValueError("query must belong to {0,...,n}^n")
        self.queries += 1
        candidates = None
        for i in self.order:
            self.coordinate_probes += 1
            matching = self.wildcards[i] | self.postings[i][state[i]]
            candidates = matching if candidates is None else candidates & matching
            if not candidates:
                return None
        return self.nodes[candidates.bit_length() - 1]

    def stats(self):
        return {"boxes": len(self.nodes), "queries": self.queries,
                "coordinate_probes": self.coordinate_probes,
                "posting_updates": self.posting_updates,
                # Logical payload only; excludes Python/container overhead.
                "posting_bits": sum(value.bit_length() for row in self.postings
                                    for value in row)
                                + sum(value.bit_length() for value in self.wildcards)}
