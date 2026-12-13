"""One-sided lifts from free boundary intervals on an ordinary wall."""

from mass_kernel_counter import LiftedWall
from mass_kernel_lift import Segment


class ForwardWall(LiftedWall):
    """The shorter one-sided test needs only the forward marker clock."""

    def lifts(self, m, x):
        """Enumerate eligible left boundaries from left to right."""
        first = max(0, len(x)-self.cap+1)
        remaining = len(x)-first+sum(x[first:])
        for k in range(first, len(x)):
            p = self.label(x[:k])
            reduced = m-p.cost+1
            if reduced <= self.cap and remaining <= p.span:
                yield k, reduced
            remaining -= 1+x[k]

    def jump(self, m, x):
        """Consecutive one-sided lifts can only move to an earlier digit."""
        result = Segment(x)
        limit = len(x)
        while True:
            pivot = next(self.lifts(m, result.end), None)
            if pivot is None:
                break
            k, _ = pivot
            assert k <= limit
            if k == limit:
                break
            part = self._lift(result.end, pivot)
            if part is None:
                break
            result = result.then(part)
            if self.label(result.end).cost < m:
                break
            limit = k
        return result if result.steps else None
