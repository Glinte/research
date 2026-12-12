"""Counts and exact indexing of native reversible rows in either sector."""

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from cut_time_anchor import forest
from cut_time_releases import _inject
from local_score_obstruction import sector
from sixteen_section import is_catalan
from snaperz import sweep


def _shift(x, amount):
    step = sweep if amount >= 0 else inverse_sweep
    for _ in range(abs(amount)):
        x = step(x)
    return x


def _branches(s, q):
    """(external singleton, paired head parameter, remaining pairs, deficit)."""
    if s == 0:
        for a in range(1, q+1, 2):
            yield False, a, q-a, 2*a-2
    else:
        for a in range(2, q+1, 2):
            yield False, a, q-a, 2*a-2
        if q == 1:
            yield True, 1, 0, 0
        for a in range(3, q+1, 2):
            yield True, a, q-a, 2*a-3


class NativeFixed:
    """Tables indexed by sector, number of pairs and number of separators."""

    def __init__(self, pairs):
        if type(pairs) is not int or pairs < 0:
            raise ValueError("expected a nonnegative pair budget")
        self.pairs = pairs
        tab = self.tab = {}
        for q in range(pairs+1):
            for s in (0, 1):
                tab[s, q, 0] = (sum(tab[1, r, d] for _, _, r, d in _branches(s, q))
                                if q else 1)
            for d in range(1, 2*(pairs-q)+1):
                for s in (0, 1):
                    tab[s, q, d] = sum(tab[s, i, 0] * tab[s^1^(i & 1), q-i, d-1]
                                       for i in range(q+1))

    def _check(self, s, q, phase):
        if (type(s) is not int or s not in (0, 1) or type(q) is not int
                or not 1 <= q <= self.pairs or type(phase) is not int):
            raise ValueError("invalid sector, pair count or phase")

    def count(self, s, q, phase=1):
        """Rows in sector s at width 2q fixed by A^phase D."""
        self._check(s, q, phase)
        if phase % 2 == 0:
            return 0
        return self.tab[s^((phase//2) & 1), q, 0]

    def reversible_cycles(self, q):
        """Ordinary native cycles preserved by a particle reflection."""
        return (self.count(0, q) + self.count(1, q)) // 2

    def crossing_count(self, q):
        """Fixed crossing edges at the mass-two cut of width 2q."""
        self._check(0, q, 1)
        if q < 2:
            raise ValueError("cut two must be internal")
        return sum(self.tab[1, q-2-2*j, 2+4*j] for j in range(q//2))

    def unrank(self, s, q, number, phase=1):
        """Unrank a point, charging ordinary sweeps for the given phase."""
        if type(number) is not int or not 0 <= number < self.count(s, q, phase):
            raise ValueError("index outside fixed set")
        h = phase//2
        return _shift(self._forest(s^(h & 1), q, 0, number), h)

    def _forest(self, s, q, d, number):
        if not q:
            return (0,)*d
        if d:
            for i in range(q+1):
                rest = s^1^(i & 1), q-i, d-1
                size = self.tab[s, i, 0] * self.tab[rest]
                if number < size:
                    u, v = divmod(number, self.tab[rest])
                    return (self._forest(s, i, 0, u) + (0,)
                            + _shift(self._forest(*rest, v), i))
                number -= size
        else:
            for outside, a, r, c in _branches(s, q):
                size = self.tab[1, r, c]
                if number < size:
                    if outside and a == 1:
                        return (2, 0)
                    z = (0,) + self._forest(1, r, c, number)
                    for _ in range(a-1):
                        z = _inject(z)
                    x = ((1, a) if outside else (a+1,)) + z
                    return sweep(x)
                number -= size
        raise AssertionError("unreachable branch")

    def rank(self, row, phase=1):
        """Exact inverse within the sector, rejecting nonmembers."""
        x = tuple(row)
        s = sector(x) if x and is_catalan(x) else None
        if s is None or s not in (0, 1) or not self.count(s, len(x)//2, phase):
            raise ValueError("not a native fixed point")
        h = phase//2
        point = _shift(x, -h)
        # Membership is cheaper to check once than at every recursive branch.
        if sweep(retiming_word(point)) != point:
            raise ValueError("not a native fixed point")
        return self._rank(s^(h & 1), point, 0)

    def _rank(self, s, row, d):
        q = sum(row)//2
        if not q:
            return 0
        if d:
            x = forest(row)[0]
            i = len(x)//2
            start = sum(self.tab[s, j, 0] * self.tab[s^1^(j & 1), q-j, d-1]
                        for j in range(i))
            t = s^1^(i & 1)
            suffix = _shift(row[2*i+1:], -i)
            return (start + self._rank(s, x, 0) * self.tab[t, q-i, d-1]
                    + self._rank(t, suffix, d-1))
        y = inverse_sweep(row)
        outside = y[0] == 1
        a = y[1] if outside else y[0]-1
        start = 0
        for left, b, r, c in _branches(s, q):
            if (left, b) == (outside, a):
                if outside and a == 1:
                    return start
                z = y[1+int(outside):]
                for _ in range(a-1):
                    z = inverse_sweep(z)
                    z = (z[0]-1,) + z[1:]
                return start + self._rank(1, z[1:], c)
            start += self.tab[1, r, c]
        raise AssertionError("unreachable branch")
