"""Forward ordinary powers and first terminal events by moving occupied cuts."""

from dataclasses import dataclass

from snaperz import sweep


@dataclass(frozen=True)
class Span:
    state: tuple[int, ...]
    ticks: int
    hit: bool = False


@dataclass
class Work:
    requests: int = 0
    hits: int = 0
    cuts: int = 0
    pushes: int = 0
    pulls: int = 0
    powers_skipped: int = 0
    gates: int = 0
    root_steps: int = 0


def _check(x, limit):
    y = tuple(x)
    if not y or any(type(a) is not int or a < 0 for a in y):
        raise ValueError("expected a nonempty nonnegative ordinary state")
    if limit is not None and (type(limit) is not int or limit < 0):
        raise ValueError("expected a nonnegative horizon")
    return y


def _ramp(mass, width, time):
    if time < width - 1:
        return (mass - time,) + (1,) * time + (0,) * (width - 1 - time)
    return (mass - time,) + (1,) * (width - 2) + (time - width + 2,)


class Counter:
    """All caches are local. Choosing the last occupied site maximizes the jump."""

    def __init__(self, *, middle=False, leaf=1, max_requests=None):
        self.middle = middle
        self.leaf = leaf
        self.max_requests = max_requests
        self.events = {}
        self.powers = {}
        self.quiet = {}
        self.work = Work()

    def first(self, x, limit=None):
        """First positive post-sweep terminal, or bounded endpoint.

        None denotes proof of no future positive terminal, only on an
        unbounded query. A bounded miss has hit=False and ticks=limit.
        """
        return self._request(_check(x, limit), limit, True)

    def power(self, x, ticks):
        if ticks is None:
            raise ValueError("a power needs a finite horizon")
        return self._request(_check(x, ticks), ticks, False).state

    def _choose(self, x):
        if self.middle:
            center = len(x) // 2
            return min((i for i in range(1, len(x)) if x[i]),
                       key=lambda i: abs(i-center), default=0)
        return next((i for i in range(len(x)-1, 0, -1) if x[i]), 0)

    def _request(self, x, limit, watch):
        self.work.requests += 1
        if self.max_requests is not None and self.work.requests > self.max_requests:
            raise RuntimeError("request budget")
        if limit == 0:
            return Span(x, 0)
        if watch and x in self.events:
            known = self.events[x]
            self.work.hits += 1
            if limit is None or known is not None and known.ticks <= limit:
                return known
            watch = False
        key = (x, limit)
        if key in self.powers and (not watch or limit <= self.quiet.get(x, 0)):
            self.work.hits += 1
            return self.powers[key]
        answer = self._run(x, limit, watch)
        if answer is None or answer.hit:
            self.events[x] = answer
        else:
            self.powers[key] = answer
            if watch:
                self.quiet[x] = max(limit, self.quiet.get(x, 0))
        return answer

    def _run(self, x, limit, watch):
        if len(x) == 1:
            if watch and x[0]:
                return Span(x, 1, True)
            return None if limit is None else Span(x, limit)
        if not x[0]:
            right = self._request(x[1:], limit, watch)
            if right is None:
                return None
            return Span((0,) + right.state, right.ticks, right.hit)
        t = 0
        seen = {}
        while limit is None or t < limit:
            if x in seen:
                if limit is None:
                    return None
                loop = t - seen[x]
                skip = (limit-t)//loop * loop
                self.work.powers_skipped += skip
                t += skip
                if t == limit:
                    break
            else:
                seen[x] = t
            h = None if limit is None else limit - t
            if h is not None and h <= self.leaf:
                for _ in range(h):
                    x = sweep(x)
                    self.work.gates += len(x)-1
                    t += 1
                    if watch and x[-1]:
                        return Span(x, t, True)
                break
            p = self._choose(x)
            if p:
                jump = self._drive(x, p, h, watch)
                if jump is None:
                    return None
                x = jump.state
                t += jump.ticks
                if jump.hit:
                    return Span(x, t, True)
                continue
            # The only occupied site is the head.
            m, w = x[0], len(x)
            if m < w:
                if h is None:
                    return None
                y = self._request(x[:m], h, False)
                return Span(y.state + x[m:], limit)
            steps = w - 1 if watch else m - 1
            if h is not None:
                steps = min(h, steps)
            x = _ramp(m, w, steps)
            t += steps
            if watch and x[-1]:
                return Span(x, t, True)
        return Span(x, t)

    def _drive(self, x, p, limit, watch):
        """Follow one occupied cut until it reaches the head or a stop."""
        self.work.cuts += 1
        q, z = x[:p], x[p:]
        t = 0
        while q and (limit is None or t < limit):
            h = None if limit is None else limit - t
            # A known right contact bounds the work needed from the left.
            # On the simultaneous tick the left event still acts first.
            if watch:
                bound = self.events.get(z)
                if bound is not None:
                    h = bound.ticks if h is None else min(h, bound.ticks)
                elif len(z) == 1 or (z[0] >= len(z) and not any(z[1:])):
                    bound = max(1, len(z)-1)
                    h = bound if h is None else min(h, bound)
            left = self._request(q, h, True)
            # If no future event is possible, both sides stay independent.
            if left is None:
                if not watch or h is not None:
                    raise AssertionError("an unbounded first-event query was required")
                right = self._request(z, None, True)
                if right is None:
                    return None
                pref = self._request(q, right.ticks, False)
                return Span(pref.state + right.state, t + right.ticks, True)
            quiet = left.ticks - int(left.hit)
            if quiet:
                right = self._request(z, quiet, watch)
                z = right.state
                t += right.ticks
                if right.hit:
                    pref = self._request(q, right.ticks, False)
                    return Span(pref.state + z, t, True)
            q = left.state
            if not left.hit:
                break
            t += 1
            if q[-1] == 1:
                self.work.pulls += 1
                q = q[:-1]
                z = sweep((1,) + z)
            else:
                self.work.pushes += 1
                q = q[:-1] + (q[-1] - 1,)
                z = sweep((z[0] + 1,) + z[1:])
            self.work.gates += len(z)-1
            if watch and z[-1]:
                return Span(q + z, t, True)
        return Span(q + z, t)

    def count(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("expected a positive width")
        root = (n,) + (0,) * (n - 1)
        p, x = max(1, n - 1), (1,) * n
        checkpoints = [(0, root)]
        while x != root:
            checkpoints.append((p, x))
            self.work.root_steps += 1
            j = max(i for i, a in enumerate(x) if a)
            jump = self._drive(x, j, None, False)
            p += jump.ticks
            x = jump.state
        bit = 0
        if p % 2 == 0:
            time, state = next((t, y) for t, y in reversed(checkpoints) if 2*t <= p)
            bit = self.power(state, p//2-time)[-1]
        return {"period": p, "epsilon": bit, "pulses": (1 + bit) * p - n + 1}
