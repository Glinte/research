"""On-demand Dyck recurrences for even native leaf indices and excursion times."""

from functools import lru_cache

E, S = -2, -1


class Sparse:
    """A leaf is a tuple of comb choices E, S or a nonnegative L subscript."""

    def __init__(self, cache_size=None):
        for name in ("run", "height", "locate", "slot", "successor", "previous",
                     "match", "unmatch", "advance", "retreat"):
            setattr(self, name, lru_cache(cache_size)(getattr(self, name)))

    def run(self, leaf):
        """Number of U steps in the ordinary run just after this leaf."""
        if not leaf or leaf[-1] > 0:
            return 1
        return 0 if leaf[-1] < 0 else 2+self.run(leaf[:-1])

    def height(self, leaf):
        """Last occupied site of the leaf."""
        if not leaf:
            return 1
        return self.height(leaf[:-1])+min(leaf[-1]+2, 2)

    def half(self, leaf):
        return self.unmatch(leaf)[1]

    def _higher(self, parent, a):
        return parent+(a+1 if a+1 < self.half(parent) else S,)

    def locate(self, label):
        """Leaf and one-based slot of the U with this lexical label."""
        if not label:
            return (), 1
        p, a = label[:-1], label[-1]
        if a == E:
            return p+(0,), 2
        if a == S:
            return p+(self.half(p)-1,), 1
        if a > 0:
            return p+(a-1,), 1
        i, d = self.locate(p)
        return i+(0,), d+2

    def slot(self, i, d):
        """Lexical U label of a specified slot in the ordinary run at i."""
        if not i:
            return ()
        if d == 1:
            return self._higher(i[:-1], i[-1])
        if d == 2:
            return i[:-1]+(E,)
        return self.slot(i[:-1], d-2)+(0,)

    def successor(self, i):
        if not i:
            return ()
        p, a = i[:-1], i[-1]
        if a > 0:
            return p+(a-1,)
        if a == S:
            return p+(self.half(p)-1,)
        j, d = (p, 0) if a == E else self.locate(p)
        if d == self.run(j):
            return self.successor(j)+(E,)
        return self.match(self.slot(j, d+1))+(S,)

    def previous(self, i):
        if not i:
            return ()
        p, a = i[:-1], i[-1]
        if a >= 0:
            return self._higher(p, a)
        if a == E:
            j = self.previous(p)
            d = self.run(j)
        else:
            j, d = self.locate(self.unmatch(p)[0])
            d -= 1
        return j+(E,) if d == 0 else self.slot(j, d)+(0,)

    def _before(self, i):
        """Last U before D_i, skipping the whole consecutive D run."""
        j = self.previous(i)
        while self.run(j) == 0:
            j = self.previous(j)
        return self.slot(j, self.run(j))

    def advance(self, i):
        """One G step on leaf indices."""
        if i and i[-1] >= 3:
            return i[:-1]+(i[-1]-3,)
        j, d = self.locate(i)
        if d < self.run(j):
            return self.match(self.slot(j, d+1))
        j = self.successor(j)
        while self.run(j) == 0:
            j = self.successor(j)
        return self.match(self.slot(j, 1))

    def retreat(self, i):
        """Inverse of G."""
        j, d = self.locate(self.unmatch(i)[0])
        if d > 1:
            return self.slot(j, d-1)
        return self._before(j)

    def match(self, label):
        """Temporal match of U_label. Search the lower G cycle by peak height."""
        if not label:
            return ()
        i, d = self.locate(label)
        p, a = i[:-1], i[-1]
        if a > 0:
            return p+(a-1,)
        target = self.height(p)+3-d
        while True:
            q = self.advance(p)
            height = self.height(q)
            if height+2 >= target:
                break
            # All the skipped L indices have this same insufficient height.
            p = q[:-1]+(q[-1] % 3,) if q and q[-1] >= 3 else q
        if height+2 == target:
            return q+(self.half(q)-1,)
        if height+1 == target:
            return q+(S,)
        # The target lies on the D ascent from the valley after U_p.
        j, _ = self.locate(p)
        for _ in range(target-self.height(p)+self.run(p)):
            j = self.successor(j)
        return j+(E,)

    def unmatch(self, i):
        """Opening U label and half-length for the excursion ending at D_i."""
        if not i:
            return (), 1
        p, a = i[:-1], i[-1]
        if a >= 0 and a+1 < self.half(p):
            return self.slot(p+(a+1,), 1), 1
        target = self.height(i)
        p = self._before(p) if a == E else self.retreat(p)
        length = 0
        while self.height(p)+2 < target:
            if p and p[-1] >= 0:
                base, b = p[:-1], p[-1]
                hops = (self.half(base)-1-b)//3
                if hops:
                    length += 3*hops+(self.run(p)-1)
                    p = base+(b+3*hops,)
            length += self.half(p)+self.run(p)+1
            p = self.retreat(p)
        d = self.height(p)+3-target
        length += target-self.height(p)+self.run(p)
        return self.slot(p+(0,), d), length

    def count(self, n):
        if type(n) is not int or n < 2 or n % 2:
            raise ValueError("positive even width required")
        if n == 2:
            return 2, 1
        last = (0,)*((n-4)//2)
        i = last
        period = visits = 0
        while True:
            if i and i[-1] >= 3:
                hops = i[-1]//3
                half = self.half(i)+hops-1
                period += 2*(half+2*hops)
                if self.height(i) == n-3:
                    visits += half
                i = i[:-1]+(i[-1] % 3,)
            else:
                half = self.half(i)
                period += 2*(half+1+self.run(i))
                if self.height(i) == n-3:
                    visits += half
                i = self.advance(i)
            if i == last:
                return period, visits
