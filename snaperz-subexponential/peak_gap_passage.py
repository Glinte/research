"""Recursively timed rightward passages for release arcs of any size."""

from cut_time_anchor import forest
from local_score_obstruction import sector
from mass_prefix import partial_sweep, project
from peak_gap_release import Release, advance, last, sigma
from sixteen_section import is_catalan
from snaperz import sweep


def lift(y, stride=1):
    """Append stride individual particles at consecutive sites after the last."""
    r = last(y)
    return y[:r+1] + (1,) * stride + (0,) * (len(y)-1-r)


def _arc(y):
    """The lower row starts F or U. Yield shorter-width rightward queries."""
    v = sweep(y)
    if last(v) == last(y):
        return 1, v
    if last(v) > last(y):
        raise ValueError("the arc must start with an isolated F or U")
    falls = 1
    while True:
        w = sweep(v)
        if last(w) > last(v):
            break
        assert last(w) < last(v)
        v = w
        falls += 1
    ticks = falls+1
    if falls == 1:
        return ticks, w
    stride = 1 if sector(y) is None else 2
    if stride == 2:
        # A native U U at the final rank ends with at least two D's.
        w = sweep(w)
        ticks += 1
        if falls == 2:
            return ticks, w
    lower = project(w, len(y)-stride)
    assert w == lift(lower, stride)
    for _ in range(falls-stride):
        t, lower = yield lower, stride
        ticks += t
    return ticks, lift(lower, stride)


def _passage(y, stride):
    """First strict rightward passage of the last particle of lift(y, stride)."""
    v = sweep(y)
    if last(v) > last(y):
        return 1, v
    ell, s = yield from _arc(y)
    a, z = sigma(s)
    if stride == 2:
        assert ell % 2 == 0 and last(sweep(z)) > last(z)
        z = partial_sweep(z)
    ticks = ell+a+stride
    for _ in range(a+1):
        t, z = yield z, stride
        ticks += t
    return ticks, z


class Table:
    def __init__(self):
        self.passages = {}
        self.arcs = {}
        self.powers = {}
        self.reuse = 0

    def _solve(self, start, key=None):
        """Iterative stack. An active-state repetition detects an infinite wait."""
        todo = [(key, start)]
        active = {key}
        answer = None
        while todo:
            x, work = todo[-1]
            try:
                y = work.send(answer)
            except StopIteration as stop:
                answer = stop.value
                todo.pop()
                active.remove(x)
                if x is not None:
                    self.passages[x] = answer
                continue
            if y in self.passages:
                self.reuse += 1
                answer = self.passages[y]
            elif y in active:
                return None
            else:
                active.add(y)
                todo.append((y, _passage(*y)))
                answer = None
        return answer

    def passage(self, y, stride=1):
        """Return (ticks, new lower row) or None if lift(y) never rises."""
        y = tuple(y)
        if not is_catalan(y):
            raise ValueError("need a Catalan input")
        if (type(stride) is not int or stride not in (1, 2)
                or (stride == 2 and sector(y) is None)):
            raise ValueError("the two-particle lift requires a native sector")
        key = y, stride
        if key in self.passages:
            return self.passages[key]
        return self._solve(_passage(*key), key)

    def arc(self, y):
        """F or primitive U ... D. Returns the exact time and full endpoint."""
        y = tuple(y)
        if not is_catalan(y):
            raise ValueError("need a Catalan input")
        if y not in self.arcs:
            result = self._solve(_arc(y))
            assert result is not None
            self.arcs[y] = result
        return self.arcs[y]

    def _binary(self, x, i):
        todo = [(x, i)]
        while todo:
            key = todo.pop()
            if key in self.powers:
                continue
            u, j = key
            if not j:
                self.powers[key] = sweep(u), u[-1]
                continue
            first = (u, j-1)
            if first not in self.powers:
                todo.extend((key, first))
                continue
            v, a = self.powers[first]
            second = (v, j-1)
            if second not in self.powers:
                todo.extend((key, second))
                continue
            w, b = self.powers[second]
            self.powers[key] = w, a+b
        return self.powers[x, i]

    def power(self, z, ticks):
        """Parked right input. Count pre-sweep visits on the final factor."""
        if type(ticks) is not int or ticks < 0:
            raise ValueError("need a nonnegative sweep count")
        cells = []
        visits = 0
        for index, v in enumerate(forest(tuple(z))):
            if index:
                cells.append(0)
            visits = 0
            if v:
                for i in range(ticks.bit_length()):
                    if ticks >> i & 1:
                        v, hits = self._binary(v, i)
                        visits += hits
                cells.extend(v)
        return tuple(cells), visits

    def count(self, width, rank):
        """One primitive packed-root lap with all construction charged."""
        if type(width) is int and width == 1 and rank is None:
            return dict(period=1, epsilon=0, pulses=1, visits=1, returns=0)
        state = start = Release.root(width, rank)
        ticks = visits = returns = 0
        while True:
            result = advance(state, self.arc, self.power)
            state = result.end
            ticks += result.ticks
            visits += result.visits
            returns += 1
            if state == start:
                return dict(period=ticks, epsilon=visits % 2, visits=visits,
                            pulses=ticks*(1+visits % 2)-width+1, returns=returns)
