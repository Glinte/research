"""Sparse queries for the every-mass two-head return and its Dyck matchings."""

from functools import lru_cache


class Heads:
    """At mass two use (). Append k at each one-particle extension."""

    def __init__(self, cache_size=None):
        for name in ("run", "height", "stays", "locate", "slot", "successor",
                     "previous", "match", "unmatch", "advance", "retreat"):
            setattr(self, name, lru_cache(cache_size)(getattr(self, name)))

    def run(self, leaf):
        if not leaf:
            return 1
        if not leaf[-1]:
            return 0
        if leaf[-1] <= self.stays(leaf[:-1]):
            return 1
        return 1+self.run(leaf[:-1])

    def height(self, leaf):
        if not leaf:
            return 1
        return self.height(leaf[:-1])+(leaf[-1] > 0)

    def stays(self, leaf):
        return self.unmatch(leaf[:-1])[1]-1 if leaf and leaf[-1] == 1 else 0

    def last(self, parent):
        return parent+(1+self.stays(parent),)

    def packed_leaf(self, r):
        if type(r) is not int or r < 2:
            raise ValueError("mass at least two required")
        leaf = ()
        for _ in range(2, r):
            leaf = self.last(leaf)
        return leaf

    def locate(self, label):
        """Location of a U label as a leaf and a one-based slot in its run."""
        if not label:
            return (), 1
        p, k = label[:-1], label[-1]
        if k <= self.stays(p):
            return p+(k+1,), 1
        j, d = self.locate(p)
        return self.last(j), d+1

    def slot(self, i, d):
        if not i:
            return ()
        if d == 1:
            return i[:-1]+(i[-1]-1,)
        return self.last(self.slot(i[:-1], d-1))

    def exit(self, i, side):
        j, d = self.locate(i) if side else (i, 0)
        if d == self.run(j):
            return self.successor(j), 0
        return self.match(self.slot(j, d+1)), 1

    def enter(self, i, head):
        """Invert the map from the last two children to the next head."""
        if head:
            j, d = self.locate(self.unmatch(i)[0])
            d -= 1
        else:
            j = self.previous(i)
            d = self.run(j)
        return (self.slot(j, d), 1) if d else (j, 0)

    def successor(self, i):
        if not i:
            return ()
        p, k = i[:-1], i[-1]
        g = self.stays(p)
        if k < g:
            return p+(k+2,)
        j, head = self.exit(p, k-g)
        return j+(head,)

    def previous(self, i):
        if not i:
            return ()
        p, k = i[:-1], i[-1]
        if k > 1:
            return p+(k-2,)
        j, side = self.enter(p, k)
        return j+(self.stays(j)+side,)

    def advance(self, i, head):
        return self.exit(i, (self.stays(i)+head) % 2)

    def retreat(self, i, head):
        j, side = self.enter(i, head)
        return j, (self.stays(j)+side) % 2

    def peak(self, i, head):
        return self.height(i)+bool(head or self.stays(i))

    def cost(self, i, head):
        g = self.stays(i)
        side = (g+head) % 2
        return g+1+side*(1+self.run(i))+(self.unmatch(i)[1]-1 if head else 0)

    def visits(self, i, head):
        if self.height(i) < len(i)+1:
            return 0
        g = self.stays(i)
        side = (g+head) % 2
        return (g+side-head)//2+(self.unmatch(i)[1] if head else 0)

    def descent_delay(self, i, side):
        """Extra time at the root of a weighted tree, zero for ordinary sweeps."""
        return 0

    def skip(self, i, head, target=None, backward=False):
        """Optional whole-period translation, keeping searched peaks below target."""
        return None

    def match(self, label):
        """Find the temporal D closing this U."""
        if not label:
            return ()
        i, d = self.locate(label)
        p, k = i[:-1], i[-1]
        if k <= self.stays(p):
            return self.successor(i)
        target = self.height(p)+2-d
        head = k % 2
        while True:
            p, head = self.advance(p, head)
            if self.peak(p, head) >= target:
                break
            step = self.skip(p, head, target)
            if step is not None:
                (p, head), _, _ = step
                if self.peak(p, head) >= target:
                    break
        return p+(head if self.height(p)+head == target else 2,)

    def unmatch(self, i):
        """Find the temporal U opening this D and the full excursion duration."""
        if not i:
            return (), 2
        p, k = i[:-1], i[-1]
        if k >= 3:
            return p+(k-3,), 2
        target = self.height(i)
        p, head = self.retreat(p, k % 2)
        duration = 1+(k == 2)
        while self.peak(p, head) < target:
            duration += self.cost(p, head)
            step = self.skip(p, head, target, backward=True)
            if step is not None:
                (p, head), elapsed, _ = step
                duration += elapsed
            p, head = self.retreat(p, head)
        g = self.stays(p)
        side = (head+g) % 2
        d = self.height(p)+2-target
        duration += target-self.height(p)+side*self.run(p)
        duration += self.descent_delay(p, side)
        return self.slot(p+(g+side,), d), duration

    def jump(self, i, head):
        """Advance one head, or skip a run of five-site translations."""
        step = self.skip(i, head)
        if step is not None:
            return step
        if i and i[-1] >= 3:
            copies = (self.stays(i[:-1])+1-i[-1])//5
            if copies:
                v = 2*copies if self.height(i) == len(i)+1 else 0
                return (i[:-1]+(i[-1]+5*copies,), head), 5*copies, v
        return self.advance(i, head), self.cost(i, head), self.visits(i, head)

    def count(self, n):
        if type(n) is not int or n < 2:
            raise ValueError("width at least two required")
        if n == 2:
            return 2, 1
        last = self.packed_leaf(n-1)
        start = (last, (self.stays(last)+1) % 2)
        state = start
        period = visits = 0
        while True:
            state, a, b = self.jump(*state)
            period += a
            visits += b
            if state == start:
                return period, visits
