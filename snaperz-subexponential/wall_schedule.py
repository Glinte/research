"""Compute all distinct active-pull returns on a packed lap in physical coordinates."""

from typing import NamedTuple

from arithmetic_return_family import inverse_sweep
from peak_gap_code import decode
from snaperz import sweep
from wall_stacks import Count


class Return(NamedTuple):
    entry: tuple
    end: tuple
    outside: int
    duration: int
    positive: bool       # Has a descendant at the head.


class Schedule:
    """A query is the physical prefix through an active pull, including its pile."""

    def __init__(self):
        self.returns = {}
        self.children = {}

    def arc(self, start):
        if start not in self.returns:
            self.returns[start] = self._arc(start)
        return self.returns[start]

    def _arc(self, start):
        if len(start) == 2:
            self.children[start] = ()
            return Return((start[1], 1), start, 2, sum(start), True)
        word = []
        z = sweep(start)
        elapsed = 1
        entry = None
        while True:
            before = sweep(z[:-2])[-1]
            if before == 1 and z[-2]:
                # The pull one cut lower empties the penultimate site.
                word.append(z[:-1])
                lower = self.arc(z[:-1])
                if z[-1]:
                    # The next lower entry immediately pulls this last pile.
                    z = inverse_sweep(lower.entry)+(z[-1],)
                    elapsed += lower.outside-1
                    break
                if sweep(lower.entry)[-1] < 2:
                    # Singleton run. The whole lower arc leaves the wall empty.
                    z = lower.end+(0,)
                    elapsed += lower.duration
                else:
                    # Old run. The spill starts one tick after the lower entry.
                    z = lower.entry+(0,)
                    elapsed += lower.outside
                continue
            if z[-1] and sweep(z[:-1])[-1] == 1:
                break
            z = sweep(z)
            elapsed += 1
            if z[-1] and entry is None:
                entry, outside = z, elapsed
        self.children[start] = tuple(word)
        positive = any(self.returns[child].positive for child in word)
        return Return(entry, z, outside, elapsed, positive)

    def count(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        if n == 1:
            return Count(1, 1, 0)
        first = decode((1,)*(n-1))+(1,)
        x = first
        period = visits = runs = 0
        while True:
            answer = self.arc(x)
            period += answer.duration
            visits += answer.duration-answer.outside+1
            runs += 1
            x = answer.end
            if x == first:
                return Count(period, visits, runs)
