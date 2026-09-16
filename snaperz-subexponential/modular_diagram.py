"""Diagnostic modular phase diagrams; not the integer countdown verifier."""

from distance_diagram import DistanceDiagram, Expr


class ModularDiagram(DistanceDiagram):
    def __init__(self, n, period, order="forward"):
        super().__init__(n, order)
        if period < 1:
            raise ValueError("positive modulus required")
        self.period = period

    def shift(self, expr, amount):
        return Expr((expr.offset + amount) % self.period, expr.node)

    def make(self, level, branches):
        if not branches:
            raise ValueError("empty node")
        # Lexicographically first completion is the translation-equivariant
        # anchor. Minimum numerical value is not equivariant modulo p.
        base = branches[min(branches)].offset % self.period
        edges = tuple((value, (expr.offset - base) % self.period, expr.node)
                      for value, expr in sorted(branches.items()))
        key = (level, edges)
        node = self.unique.get(key)
        if node is None:
            node = self.next_id
            self.next_id += 1
            self.nodes[node] = key
            self.unique[key] = node
        return Expr(base, node)

    def evaluate(self, expr, state):
        result = super().evaluate(expr, state)
        return None if result is None else result % self.period

    def stats(self, expr):
        # Integer min/max of the summed edge offsets are not modular extrema.
        ordinary = super().stats(expr)
        return {key: ordinary[key] for key in ("nodes", "edges", "cardinality")}

    def from_integer(self, source, expr):
        """Convert a shared integer diagram without enumerating its states."""
        if (source.n, source.order) != (self.n, self.order):
            raise ValueError("incompatible coordinates")
        converted = {0: Expr(0, 0)}
        for node in sorted(source.reachable(expr), key=lambda v: source.nodes[v][0], reverse=True):
            level, edges = source.nodes[node]
            converted[node] = self.make(level, {a: self.shift(converted[child], weight)
                                                for a, weight, child in edges})
        return self.shift(converted[expr.node], expr.offset)

    def verify(self, *args, **kwargs):
        raise NotImplementedError("modular labels are not integer countdown certificates")
