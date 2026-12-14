"""A single weighted path with two types of edges and no long return calls."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from reverse_erasure import dual
from terminal_turns import Link, Turn, enter


@dataclass(frozen=True)
class Vertex:
    lower: bool
    turn: Turn

    def mirror(self):
        return Vertex(self.lower, self.turn.reflect())

    def cross(self, label):
        """Second matching, using the result of reading this turn."""
        if isinstance(label, Link):
            return Vertex(self.lower, label.flip().turn())
        if self.lower:
            return Vertex(False, enter(dual(label+(1,))))
        y = dual(label)
        if y and y[-1]:
            return Vertex(True, enter(y[:-1]))
        return Vertex(False, enter(inverse_sweep(y)))

    def weight(self, label):
        """Contribution to (period, terminal visits), independent of orientation."""
        outside = not isinstance(label, Link)
        cost = self.turn.base if outside else self.turn.base - label.discount
        if self.lower:
            return cost - int(outside), cost - int(outside)
        return cost, int(outside)


def component(n):
    """Stream each vertex and its decoding exactly once, in path order."""
    if type(n) is not int or n < 2:
        raise ValueError("width at least two required")
    vertex = Vertex(False, enter((1,)*(n-2)))
    cross = True
    while True:
        label = vertex.turn.read()
        yield vertex, label
        other = vertex.cross(label) if cross else vertex.mirror()
        if vertex == other:
            return
        vertex, cross = other, not cross


def packed(n):
    if n == 1 and type(n) is int:
        return dict(period=1, epsilon=0, pulses=1, visits=1, vertices=0)
    period = visits = vertices = 0
    for v, label in component(n):
        p, t = v.weight(label)
        period += p
        visits += t
        vertices += 1
    epsilon = visits % 2
    return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1,
                visits=visits, vertices=vertices)
