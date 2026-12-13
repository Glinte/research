"""Forward wall recursion with exact debit limits and arbitrary free cuts."""

from typing import NamedTuple

from wall_kernels import runs
from wall_stacks import Count


class Name(NamedTuple):
    digits: tuple
    birth: tuple
    free: tuple

    def append(self, digit, cost, span):
        return Name(self.digits+(digit,), self.birth+(cost,), self.free+(span,))

    def parent(self):
        return Name(self.digits[:-1], self.birth[:-1], self.free[:-1])

    def clocks(self):
        """Scheduled pulls of the marker, from left to right."""
        clock = len(self.digits)+sum(self.digits)
        yield clock
        for digit in self.digits:
            clock -= 1+digit
            yield clock

    def suffix(self, k):
        """Project across the eligible digit at k, with the free times clipped."""
        offset = self.birth[k]-1
        b = tuple(m-offset for m in self.birth[k+1:])
        g = tuple(min(v, t) for v, t in zip(self.free, self.clocks()))
        return Name(self.digits[k+1:], b, g[k+1:])


class Path(NamedTuple):
    end: Name
    ticks: int = 0
    positive: int = 0  # sum of run lengths, excluding one departure per run
    debit: int = 0
    steps: int = 0

    def then(self, other):
        return Path(other.end, self.ticks+other.ticks, self.positive+other.positive,
                    self.debit+other.debit, self.steps+other.steps)

    def replay(self, x):
        """Preserve the caller's free times for every unchanged scheduled pull."""
        if self.ticks > len(x.digits)+sum(x.digits):
            return self
        y = self.end
        g = tuple(v if l == self.ticks+r else w
                  for v, w, l, r in zip(x.free, y.free, x.clocks(), y.clocks()))
        return Path(Name(y.digits, y.birth, g), *self[1:])

    def lift(self, x, k):
        y = self.end
        digits = x.digits[:k]+(x.digits[k]-self.debit,)+y.digits
        offset = x.birth[k]-1
        birth = x.birth[:k+1]+tuple(m+offset for m in y.birth)
        end = Name(digits, birth, x.free[:k+1]+y.free)
        return Path(end, self.ticks, self.positive, 0, self.steps).replay(x)


class DebitWall:
    """Single QW steps and maximal lifts, both stopped by a debit budget."""

    def __init__(self):
        self.choice = {}
        self.single = {}
        self.rejected = {}
        self.powers = {}
        self.outer = 0

    def choose(self, x):
        """Rightmost affordable pivot of a fresh name, or None."""
        if x.digits not in self.choice:
            found = None
            clocks = tuple(x.clocks())
            for k in reversed(range(len(x.digits))):
                if x.free[k] < clocks[k]:
                    continue
                u = x.suffix(k)
                a = self.step(u.birth[-1], u, x.digits[k])
                if a is not None:
                    found = k
                    break
            self.choice[x.digits] = found
        return self.choice[x.digits]

    def step(self, m, x, budget):
        """One QW step at mass m. Return None exactly when its debit exceeds budget."""
        key = m, x.digits
        if key in self.single:
            a = self.single[key]
            return a.replay(x) if a.debit <= budget else None
        if self.rejected.get(key, -1) >= budget:
            return None
        k = self.choose(x) if x.birth[-1] == m else None
        if k is None:
            a = self._direct(m, x, budget)
        else:
            u = x.suffix(k)
            a = self.step(u.birth[-1], u, x.digits[k]).lift(x, k)
        if a is None:
            self.rejected[key] = budget
        else:
            self.single[key] = a
        return a

    def _direct(self, m, x, budget):
        if not x.digits:
            return Path(x, m, m-2, m, 1) if m <= budget else None
        p = x.parent()
        v = x.digits[-1]
        a = m-p.birth[-1]
        if v > a:
            y = p.append(v-a-1, p.birth[-1]+1, 0)
            ticks, debit = a+1, 0
        elif v:
            part = self.step(m-v, p, budget)
            if part is None:
                return None
            gap = part.ticks-part.positive
            y = part.end.append(part.positive, m-v+1, gap-1)
            ticks, debit = v+gap, part.debit
        else:
            part = self.step(m, p, budget)
            if part is None:
                return None
            if part.end.birth[-1] == m:
                more = self.run(part.end, budget-part.debit)
                if more.end.birth[-1] == m:
                    return None
                part = part.then(more)
            z = part.end
            r = z.birth[-1]
            if z.free[-1]:
                y = z.append(z.free[-1]-1, r+1, 0)
                ticks, debit = part.ticks+1-z.free[-1], part.debit
            else:
                last = self.step(r, z, budget-part.debit)
                if last is None:
                    return None
                gap = last.ticks-last.positive
                y = last.end.append(last.positive, r+1, gap-1)
                ticks, debit = part.ticks+gap, part.debit+last.debit
        return Path(y, ticks, m-y.birth[-1]+y.free[-1], debit, 1)

    def move(self, x, budget):
        """At a fresh name take a maximal lift if possible, otherwise one step."""
        if x.digits in self.powers:
            a = self.powers[x.digits][0]
            return a.replay(x) if a.debit <= budget else None
        k = self.choose(x)
        if k is None:
            a = self.step(x.birth[-1], x, budget)
            if a is None:
                return None
        else:
            a = self.run(x.suffix(k), x.digits[k]).lift(x, k)
        self.powers[x.digits] = [a]
        return a

    def _power(self, x, level):
        """Compose only known moves, clipping at the first lower birth."""
        rows = self.powers.get(x.digits)
        if not rows:
            return None
        if level < len(rows):
            return rows[level].replay(x)
        a = self._power(x, level-1)
        if a is None:
            return None
        if a.end.birth[-1] == x.birth[-1]:
            b = self._power(a.end, level-1)
            if b is None:
                return None
            a = a.then(b)
        rows.append(a)
        return a

    def run(self, x, budget):
        """Longest affordable path from a fresh name, stopping at a lower birth."""
        m = x.birth[-1]
        result = Path(x)
        while result.end.birth[-1] == m:
            a = self.move(result.end, budget-result.debit)
            if a is None:
                break
            level = 0
            while a.end.birth[-1] == m:
                level += 1
                b = self._power(result.end, level)
                if b is None or result.debit+b.debit > budget:
                    break
                a = b
            result = result.then(a)
        return result

    def count(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        if n == 1:
            return Count(1, 1, 0)
        origin = Name((0,)*(n-2), tuple(range(2, n+1)),
                      tuple(runs(i, 1).first for i in range(1, n)))
        result = Path(origin)
        while True:
            result = result.then(self.move(result.end, 4**(n+1)))
            self.outer += 1
            if result.end.digits == origin.digits:
                return Count(result.ticks, result.positive+result.steps, result.steps)
