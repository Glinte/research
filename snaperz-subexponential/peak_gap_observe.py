"""Initial-portal distances and terminal counts at binary mass."""

from dataclasses import dataclass

from binary_mass_retiming import retiming_word_fast
from peak_gap_four_count import Counter
from peak_gap_kernel import EXPONENTS
from snaperz import sweep


@dataclass(frozen=True)
class Wall:
    period: int
    terminal_max: int
    terminal_one: int
    full_gap_mass: int
    portal_from_o: int | None
    portal_from_root: int | None


def _track(y, k, maximum):
    """Advance k ordinary sweeps, counting pre-step terminals."""
    if len(y) == 1:
        return y, k*(y[0] == maximum), k*(y[0] == 1)
    top = one = 0
    while k:
        if y[0] > 1 and all(y[1:-1]):
            r = min(y[0]-1, k)
            top += y[-1] <= maximum < y[-1]+r
            one += y[-1] <= 1 < y[-1]+r
            y = (y[0]-r,) + y[1:-1] + (y[-1]+r,)
            k -= r
        else:
            top += y[-1] == maximum
            one += y[-1] == 1
            y = sweep(y)
            k -= 1
    return y, top, one


def observe_step(x, d, q):
    """One LS return, starting the clock after the initial pipeline.

    Input is the unshifted residual word in reflected coordinates.
    Requires at least two cells. The two terminal values counted are
    the maximum at this mass and one, which can coincide.
    """
    s = len(x)
    a = x[0]
    maximum = sum(x)-s+1
    if s < 2 or a < 1 or maximum < 1:
        raise ValueError("invalid residual word")
    y = (0,) + retiming_word_fast(x[1:])
    top = one = 0
    for _ in range(min(a, s-1)):
        top += y[-1] == maximum
        one += y[-1] == 1
        y = sweep((y[0]+1,) + y[1:])
    if a >= s:
        if y[-1]:
            raise AssertionError("injection did not saturate")
        one += int(a > s)
        y = y[:-1] + (a-s+1,)
    v, t, u = _track(y, q, maximum)
    z, r, w = _track(v[1:], d, maximum)
    target = v[:1] + retiming_word_fast(z)
    return target, top+t+r, one+u+w


class ObservedCounter(Counter):
    """The four-cell period algorithm with two more clock coordinates."""

    zero = (0, 0, 0, 0, 0)

    def __init__(self, d, q):
        super().__init__(d, q)
        # Keep every transported large value far from the tests for one.
        self.threshold = 3*self.n+10
        self.large = 24*self.n
        self.table = {}

    def _counts(self, x, key):
        if key not in self.table:
            _, top, one = observe_step(self.decode(x), self.d, self.q)
            if top:
                raise AssertionError("terminal maximum with several large values")
            self.table[key] = top, one
        return self.table[key]

    def advance(self, x):
        target, weights = super().advance(x)
        length = weights[1]
        key = self.key(x)
        if length == 1 and key is not None:
            top, one = self._counts(x, key[:-1])
            return target, weights+(top, one)
        z, top, one = observe_step(self.decode(x), self.d, self.q)
        y = self.encode(z)
        if length > 1:
            m = self.lap_length(y)
            laps, rem = divmod(length-1, m)
            for i in range(min(length-1, m)):
                s = min(y)
                t, u = self._counts(y, (y.index(s), s))
                top += (laps+(i < rem))*t
                one += (laps+(i < rem))*u
                y = self.step(y)
        return target, weights+(top, one)


def observed_wall(width, mass):
    """Readouts at widths 2..14 and 17..21, with mass >= width.

    Times are nonnegative offsets from the indicated starting state
    to the portal Z. An absent portal gives None for both distances.
    """
    if (type(width) is not int or type(mass) is not int or mass < width
            or width not in (*range(2, 15), *range(17, 22))):
        raise ValueError("expected width 2..14 or 17..21 and mass >= width")
    beta = mass-width+1
    if width == 2:
        return Wall(mass, 1, 1, beta, 1, 0)
    if width == 21 and mass >= 451:
        return Wall(790*mass + 122370, 12, 3603, 0, None, None)
    k = max(r for r in EXPONENTS if r < width)
    s = width-k
    d, q = 2*k-1, EXPONENTS[k]
    m = mass-k
    if s == 1:
        p = m+d+q
        top = q+1
        one = top if beta == 1 else 1
        mark = beta if width in (3, 5) else 0
    elif s == 4:
        p, _, mark, top, one = ObservedCounter(d, q).totals(m)
    else:
        p = top = one = mark = 0
        x = root = (m,) + (0,) * (s-1)
        while True:
            p += x[0]+d+q
            if not any(x[1:-1]):
                mark += x[-1]
            x, t, u = observe_step(x, d, q)
            top += t
            one += u
            if x == root:
                break
    if mark != beta:
        return Wall(p, top, one, mark, None, None)
    if (p-beta) % 2:
        raise AssertionError("portal parity mismatch")
    offset = (p-beta)//2
    return Wall(p, top, one, mark, offset, (mass-1+offset) % p)
