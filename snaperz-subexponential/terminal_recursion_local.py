"""Translate individual Dyck matches, leaf edges and head edges to shorter names."""

from functools import lru_cache

from terminal_recursion_translation import Translated


class Local(Translated):
    """Use actual ancestral clocks as margins. No local table is required."""

    def __init__(self, suffixes, limit=None, cache_size=None):
        if limit is not None and (type(limit) is not int or limit < 2):
            raise ValueError("local suffix limit must be at least two")
        super().__init__(suffixes, cache_size)
        self.limit = limit
        self.summary = lru_cache(cache_size)(self._summary)

    def _summary(self, z):
        """For a valid name, its raw clock and the maximum over its ancestors."""
        if not z:
            return 1, 1
        p, k = z[:-1], z[-1]
        info = self.summary(p)
        if info is None or k < 0:
            return None
        clock, margin = info
        if k == 0:
            clock += 1
        elif k == 1:
            clock += self.unmatch(p)[1]
        elif k <= self.stays(p)+1:
            clock += 2-k
        else:
            return None
        return clock, max(clock, margin)

    def _cuts(self, i, extra=0):
        """All valid suffixes at a sufficiently long ancestral stay."""
        first = 0 if self.limit is None else max(0, len(i)+1+extra-self.limit)
        for t in range(first, len(i)):
            # Every suffix leaf needs at least its mass minus one stopped ticks.
            if i[t] < len(i)-t+1+extra:
                continue
            z = i[t+1:]
            info = self.summary(z)
            if info is not None and info[1] < i[t]:
                yield i[:t], i[t], z, info[0]

    def stays(self, i):
        if not i or i[-1] != 1:
            return 0
        for _, _, z, _ in self._cuts(i):
            return self.stays(z)
        return super().stays(i)

    def successor(self, i):
        for p, k, z, t in self._cuts(i):
            w = self.successor(z)
            clock, margin = self.summary(w)
            j = k+self.run(z)+self.stays(z)+1+clock-t
            if margin < j <= self.stays(p)+1:
                return p+(j,)+w
        return super().successor(i)

    def previous(self, i):
        for p, k, z, t in self._cuts(i):
            w = self.previous(z)
            clock, margin = self.summary(w)
            j = k-self.run(w)-self.stays(w)-1+clock-t
            if margin < j:
                return p+(j,)+w
        return super().previous(i)

    def _opening_fits(self, z, k):
        leaf, _ = self.locate(z)
        wrap = self.run(z) == len(z)+1
        return self.summary(leaf)[1] < k+wrap

    def match(self, i):
        for p, k, z, t in self._cuts(i):
            w = self.match(z)
            clock, margin = self.summary(w)
            j = k+self.run(z)+self.stays(z)+self.unmatch(w)[1]+clock-t
            if margin < j <= self.stays(p)+1 and self._opening_fits(z, k):
                return p+(j,)+w
        return super().match(i)

    def unmatch(self, i):
        if i and i[-1] < 3:
            for p, k, z, t in self._cuts(i):
                w, cost = self.unmatch(z)
                clock, margin = self.summary(w)
                j = k-self.run(w)-self.stays(w)-cost+clock-t
                if margin < j and self._opening_fits(w, j):
                    return p+(j,)+w, cost
        return super().unmatch(i)

    def advance(self, i, head):
        for p, k, z, _ in self._cuts(i, 1):
            t, initial = self.summary(z+(head,))
            if initial >= k:
                continue
            w, side = self.advance(z, head)
            u, final = self.summary(w+(side,))
            j = k+self.cost(z, head)+u-t
            if final < j <= self.stays(p)+1:
                return p+(j,)+w, side
        return super().advance(i, head)

    def retreat(self, i, head):
        for p, k, z, _ in self._cuts(i, 1):
            t, initial = self.summary(z+(head,))
            if initial >= k:
                continue
            w, side = self.retreat(z, head)
            u, final = self.summary(w+(side,))
            j = k-self.cost(w, side)+u-t
            if final < j:
                return p+(j,)+w, side
        return super().retreat(i, head)
