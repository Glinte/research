"""Interior lifts of reduced wall orbits, with an elapsed-time budget."""

from bisect import bisect_right
from dataclasses import dataclass

from wall_even import Even


def present(table, m, x):
    """Check a name from its prefixes without entering a larger mass."""
    unit = getattr(table, "unit", 1)
    if m < unit:
        return False
    for k, v in enumerate(x):
        row = table.label(x[:k])
        if unit == 2 and row.cost >= m:
            return False
        if not 0 <= v < row.length(m):
            return False
    return True


def reserve(table, x):
    """A(x), the amount of room required above the initial low digit."""
    q, c, span = table.label(x)
    unit = getattr(table, "unit", 1)
    return unit*(1+len(x))+sum(x)+sum(q)-c+span


@dataclass(frozen=True)
class Segment:
    end: tuple
    steps: int = 0
    ticks: int = 0
    positive: int = 0
    debit: int = 0

    def then(self, part):
        return Segment(part.end, self.steps+part.steps, self.ticks+part.ticks,
                       self.positive+part.positive, self.debit+part.debit)

    def loops(self, copies):
        """For a closed segment, return an arbitrary nonnegative power."""
        return Segment(self.end, copies*self.steps, copies*self.ticks,
                       copies*self.positive, copies*self.debit)


def transition(table, m, x, induced=False):
    """One QW or QJ step. Use the units of the supplied table."""
    y, d = (table.inside if induced else table.outside)(m, x)
    label = table.label(y)
    positive = label.length(m)
    ticks = d+positive
    debit = ticks+sum(label.mate)-sum(x)
    assert debit >= 0
    return Segment(label.mate, 1, ticks, positive, debit)


class Interior:
    """Index one reduced orbit of QW or QJ, constructing every reduced edge."""

    def __init__(self, m, x, *, induced=False, table=None):
        self.table = table or Even()
        old = induced and getattr(self.table, "unit", 1) == 1
        if not present(self.table, m, x) or old and not self.table.label(x).length(m):
            raise ValueError("the reduced name must belong to the indicated domain")
        self.m = m
        self.induced = induced
        self.arcs = [Segment(x)]
        while True:
            last = self.arcs[-1]
            step = transition(self.table, m, last.end, induced)
            self.arcs.append(last.then(step))
            if step.end == x:
                break
        self.costs = [a.debit for a in self.arcs]
        self.lap = self.arcs[-1]
        assert self.lap.debit == self.lap.ticks > 0

    def through(self, budget):
        """Longest reduced prefix with total debit at most the budget."""
        if budget < 0:
            raise ValueError("nonnegative budget required")
        copies, rest = divmod(budget, self.lap.debit)
        i = bisect_right(self.costs, rest)-1
        return self.lap.loops(copies).then(self.arcs[i])

    def lift(self, prefix, digit, *, reverse=False):
        """Return mass in table units, source and the longest certified interior segment.

        In forward order the map is QW (or QJ). In reverse order it is
        WQ (or JQ), with positive durations charged at the output.
        """
        p = self.table.label(prefix)
        x = self.arcs[0].end
        budget = p.span-1-digit-reserve(self.table, x) if reverse else digit
        if not 0 <= budget <= p.span-1-reserve(self.table, x):
            raise ValueError("insufficient room for the low stack")
        part = self.through(budget)
        if reverse:
            x = self.table.label(x).mate
            end = self.table.label(part.end).mate
            v = p.span-1-(budget-part.debit)-reserve(self.table, end)
        else:
            end = part.end
            v = digit-part.debit
        start = prefix+(digit,)+x
        result = prefix+(v,)+end
        return (self.m+p.cost-1, start,
                Segment(result, part.steps, part.ticks, part.positive))
