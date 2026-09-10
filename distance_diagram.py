"""Sparse integer edge-valued diagrams and local distance-certificate checks.

Nodes store every coordinate level; a missing edge means undefined. Residual
functions share a node exactly when their domains agree and values differ by
a constant. Every stored node has minimum value zero.
"""

from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class Expr:
    offset: int
    node: int


class CertificateSizeExceeded(ValueError):
    pass


class DistanceDiagram:
    def __init__(self, n, order="forward"):
        if n < 1 or order not in ("forward", "reverse"):
            raise ValueError("positive length and forward/reverse order required")
        self.n = n
        self.order = order
        self.nodes = {}  # id -> (level, ((value, offset, child), ...))
        self.unique = {}
        self.next_id = 1  # terminal 0 represents the constant zero

    @staticmethod
    def shift(expr, amount):
        return Expr(expr.offset + amount, expr.node)

    def make(self, level, branches):
        if not branches:
            raise ValueError("empty node")
        base = min(expr.offset for expr in branches.values())
        edges = tuple((value, expr.offset - base, expr.node)
                      for value, expr in sorted(branches.items()))
        key = (level, edges)
        node = self.unique.get(key)
        if node is None:
            node = self.next_id
            self.next_id += 1
            self.nodes[node] = key
            self.unique[key] = node
        return Expr(base, node)

    def coordinates(self, state):
        return tuple(state) if self.order == "forward" else tuple(reversed(state))

    def from_rows(self, rows):
        """Oracle construction: explicitly consumes every supplied state/label."""
        rows = [(self.coordinates(state), value) for state, value in rows]
        trie_nodes = 0

        def build(level, entries):
            nonlocal trie_nodes
            if level == self.n:
                values = {value for _, value in entries}
                if len(values) != 1:
                    raise ValueError("conflicting labels")
                return Expr(values.pop(), 0)
            trie_nodes += 1
            groups = {}
            for state, value in entries:
                groups.setdefault(state[level], []).append((state, value))
            return self.make(level, {a: build(level + 1, group) for a, group in groups.items()})

        result = build(0, rows)
        build = None
        return result, trie_nodes

    def evaluate(self, expr, state):
        offset, node = expr.offset, expr.node
        for value in self.coordinates(state):
            if node == 0:
                raise ValueError("premature terminal")
            _, edges = self.nodes[node]
            branch = next(((weight, child) for a, weight, child in edges if a == value), None)
            if branch is None:
                return None
            weight, node = branch
            offset += weight
        if node != 0:
            raise ValueError("state has wrong length")
        return offset

    def reachable(self, *roots):
        seen = set()
        pending = [root.node for root in roots]
        while pending:
            node = pending.pop()
            if node == 0 or node in seen:
                continue
            seen.add(node)
            pending.extend(child for _, _, child in self.nodes[node][1])
        return seen

    def collect(self, *roots):
        keep = self.reachable(*roots)
        for node in self.nodes.keys() - keep:
            key = self.nodes.pop(node)
            del self.unique[key]

    def stats(self, expr):
        reachable = self.reachable(expr)
        memo = {0: (1, 0, 1)}  # cardinality, max value, number of zeros
        for node in sorted(reachable, key=lambda v: self.nodes[v][0], reverse=True):
            edges = self.nodes[node][1]
            memo[node] = (
                sum(memo[child][0] for _, _, child in edges),
                max(weight + memo[child][1] for _, weight, child in edges),
                sum(memo[child][2] for _, weight, child in edges if weight == 0),
            )
        count, maximum, minima = memo[expr.node]
        return {"nodes": len(reachable),
                "edges": sum(len(self.nodes[node][1]) for node in reachable),
                "cardinality": count, "minimum": expr.offset,
                "maximum": expr.offset + maximum, "minimizers": minima}

    def membership(self, expr):
        memo = {0: Expr(0, 0)}
        for node in sorted(self.reachable(expr), key=lambda v: self.nodes[v][0], reverse=True):
            level, edges = self.nodes[node]
            memo[node] = self.make(level, {a: memo[child] for a, _, child in edges})
        return memo[expr.node]

    def replace(self, expr, state, value):
        coordinates = self.coordinates(state)

        def update(current, level, target):
            if level == self.n:
                assert current.node == 0
                return Expr(target, 0)
            depth, edges = self.nodes[current.node]
            assert depth == level
            branches = {a: Expr(weight, child) for a, weight, child in edges}
            a = coordinates[level]
            branches[a] = update(branches[a], level + 1, target - current.offset)
            return self.shift(self.make(level, branches), current.offset)

        result = update(expr, 0, value)
        update = None
        return result

    def precompose_gate(self, expr, physical_index):
        """Compute f composed with gate i by rearranging two adjacent levels.

        Invert each supported output pair to its unique input pair. This is
        symbolic over shared residual nodes, not enumeration of full states.
        """
        level = physical_index if self.order == "forward" else self.n - 2 - physical_index
        memo = {}

        def inverse(c, d):
            if c == 0:
                return 0, d
            if d == 0:
                return 1, c - 1
            return c + 1, d - 1

        def transform(node):
            if node in memo:
                return memo[node]
            depth, edges = self.nodes[node]
            if depth < level:
                result = self.make(depth, {a: self.shift(transform(child), weight)
                                           for a, weight, child in edges})
            else:
                assert depth == level
                groups = {}
                for c, first_weight, child in edges:
                    next_depth, next_edges = self.nodes[child]
                    assert next_depth == level + 1
                    for d, second_weight, grandchild in next_edges:
                        if self.order == "forward":
                            a, b = inverse(c, d)
                        else:
                            b, a = inverse(d, c)
                        branches = groups.setdefault(a, {})
                        assert b not in branches
                        branches[b] = Expr(first_weight + second_weight, grandchild)
                result = self.make(level, {a: self.make(level + 1, branches)
                                           for a, branches in groups.items()})
            memo[node] = result
            return result

        result = self.shift(transform(expr.node), expr.offset)
        memo.clear()
        transform = None
        return result

    def precompose_sweep(self, expr, retain=(), observe=None, node_limit=None):
        current = expr
        for i in reversed(range(self.n - 1)):
            current = self.precompose_gate(current, i)
            allocated = len(self.nodes)
            current_size = len(self.reachable(current))
            if node_limit is not None and current_size > node_limit:
                raise CertificateSizeExceeded("intermediate exceeds the valid-certificate width bound")
            self.collect(expr, current, *retain)
            if observe:
                observe({"gate": i, "allocated_nodes_before_gc": allocated,
                         "retained_nodes": len(self.nodes),
                         "current_nodes": current_size})
        return current

    def verify(self, expr, period, midpoint=None, observe=None):
        """Verify a period and optional midpoint witness without orbit traversal.

        The diagram is generated by trusted constructors here; this is not a
        parser/validator for arbitrary serialized graph data.
        """
        root = (self.n,) + (0,) * (self.n - 1)
        metrics = self.stats(expr)
        if period < 1 or metrics["minimum"] != 0 or metrics["minimizers"] != 1:
            return False
        if metrics["cardinality"] != period or metrics["maximum"] != period - 1:
            return False
        if self.evaluate(expr, root) != 0:
            return False
        if any(not 0 <= a <= self.n for node in self.reachable(expr)
               for a, _, _ in self.nodes[node][1]):
            return False
        expected = self.replace(self.shift(expr, -1), root, period - 1)
        try:
            # Each coordinate cut is crossed once. A one-state correction to
            # a global additive shift changes each residual width by at most 1.
            actual = self.precompose_sweep(expr, retain=(expected,), observe=observe,
                                          node_limit=metrics["nodes"] + self.n)
        except CertificateSizeExceeded:
            return False
        if actual != expected:
            return False
        if period % 2 == 0:
            return midpoint is not None and self.evaluate(expr, midpoint) == period // 2
        return True
