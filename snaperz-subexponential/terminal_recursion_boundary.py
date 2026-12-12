"""Contract the high-excess paths for the two-threshold boundary return."""

from functools import lru_cache

from peak_gap_code import descend, extend
from peak_gap_terminal import lift, reverse, slack


def is_lift(x, s):
    return bool(x and x[-1] and slack(x) == s)


class Folded:
    """Optional local memoization of R_h and the reflected first return B."""

    def __init__(self, cache_size=0):
        self.hit = lru_cache(cache_size)(self._hit)
        self.bound = lru_cache(cache_size)(self._bound)

    def _hit(self, x, s, h):
        if h not in (1, 2) or s < slack(x) or s < 0:
            raise ValueError("invalid threshold or surplus bound")
        if not x:
            return (), 1
        v, drop = descend(x)
        if not drop:
            return v, 1
        if h == 1:
            w, cost = self.hit(v, s, 2)
        else:
            w, cost = self.bound(reverse(v, s), s)
        return lift(w, s), 1+cost

    def _bound(self, x, s):
        """Compute B(x) = Ret_(V_s)(R1_(s+1) R2_(s+1)) E_s(x)."""
        if s < slack(x) or s < 0:
            raise ValueError("insufficient surplus")
        t = s+1
        y = x
        for elapsed in range(2):
            if is_lift(y, s):
                w = extend(y[:-1], 0)
                color = 2-elapsed
                break
            y = extend(y, 0)
        else:
            return reverse(y, s), 2

        while True:
            # At L_t(w), take the internal edge of the current copy.
            if color == 1:
                u, cost = self.hit(reverse(w, t), t, 2)
            else:
                u, cost = self.bound(w, t)
            if u == w:
                return x, 2*elapsed+2+cost
            elapsed += 1+cost
            w = u

            # Follow the marker chain up to the next lift or a low edge.
            v, drop = descend(w)
            if drop:
                y, cost = self.hit(v, t, 2)
                u = extend(reverse(y, t), 1)
            elif slack(v) == t:
                u, cost = reverse(v, t), 0
            else:
                y = lift(v, s)
                if color == 2:
                    return y, elapsed+1
                v, drop = descend(y)
                if not drop:
                    return v, elapsed+2
                u, cost = reverse(v, t), 1

            if cost % 2 == 0:
                color = 3-color
            elif u == w:
                return x, 2*elapsed+1+cost
            w = u
            elapsed += cost
