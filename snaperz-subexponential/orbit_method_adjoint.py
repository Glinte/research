"""Adjoint of the stopped marker, assembled with smaller forward queries."""

from collections import Counter as Ledger
from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import retiming_word_fast
from orbit_method_cut import Counter, Span


@dataclass(frozen=True)
class Transfer:
    absorbed: int
    wait: int


def contact_reflection(x, ledger):
    """K on the actual mass shell, using the retiming of all particle ranks."""
    y = retiming_word_fast(x, ledger)
    ticks = max(0, sum(x) - 1)
    ledger["reflection_gates"] += ticks * (len(x) - 1)
    for _ in range(ticks):
        y = inverse_sweep(y)
    return y


class Adjoint:
    def __init__(self, **options):
        self.counter = Counter(**options)
        self.work = Ledger()

    def jump(self, x, trace=None):
        """One reverse adjoint jump, or None if no prefix absorbs everything."""
        x = tuple(x)
        if not x or not x[0] or any(type(a) is not int or a < 0 for a in x):
            raise ValueError("expected a nonnegative word with positive head")
        n = len(x)
        left = x[:1]
        right = retiming_word_fast(x[1:], self.work)
        missing = sum(right)
        if not missing:
            return Span(x, 0)
        t = 0
        while missing:
            self.work["stages"] += 1
            r = right[0]
            right = right[1:]
            left = left[:-1] + (left[-1] + r,)
            missing -= r
            t += r
            if not missing:
                if trace is not None:
                    trace.append(Transfer(r, 0))
                break
            event = self.counter.first(left + (0,))
            if event is None:
                return None
            left = event.state
            right = self.counter.power(right, event.ticks)
            t += event.ticks
            if trace is not None:
                trace.append(Transfer(r, event.ticks))
        y = contact_reflection(left, self.work)
        return Span(y + (0,) * (n - len(y)), t)

    def count(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("expected a positive width")
        root = (n,) + (0,) * (n-1)
        x = inverse_sweep(root)
        self.work["initial_gates"] += n - 1
        p = 1
        stops = [(0, root)]
        while x != root:
            self.work["jumps"] += 1
            stops.append((p, x))
            answer = self.jump(x)
            if answer is None:
                raise AssertionError("unreachable on a root orbit")
            x, p = answer.state, p + answer.ticks
        bit = 0
        if p % 2 == 0:
            # From a later inverse checkpoint, forward time decreases.
            t, state = next((t, y) for t, y in stops + [(p, root)] if 2*t >= p)
            bit = self.counter.power(state, t - p//2)[-1]
        return {"period": p, "epsilon": bit, "pulses": (1 + bit) * p - n + 1}
