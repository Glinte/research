"""Translate individual Dyck matches, leaf edges and head edges to shorter names."""

from functools import lru_cache

from terminal_recursion_translation import Translated


class Lifts:
    """Lift queries answered by the ordinary suffix, even at a weighted seed."""

    def _cuts(self, i, extra=0, limit=None):
        """All valid suffixes at a sufficiently long ancestral stay."""
        if limit is None:
            limit = self.limit
        first = 0 if limit is None else max(0, len(i)+1+extra-limit)
        for t in range(first, len(i)):
            # Every suffix leaf needs at least its mass minus one stopped ticks.
            if i[t] < len(i)-t+1+extra:
                continue
            z = i[t+1:]
            info = self.ordinary.summary(z)
            if info is not None and info[1] < i[t]:
                yield i[:t], i[t], z, info[0]

    def stays(self, i):
        if i and i[-1] == 1:
            for _, _, z, _ in self._cuts(i):
                return self.ordinary.stays(z)
        return super().stays(i)

    def successor(self, i):
        o = self.ordinary
        for p, k, z, t in self._cuts(i):
            w = o.successor(z)
            clock, _ = o.summary(w)
            j = k+o.run(z)+o.stays(z)+1+clock-t
            if j <= self.stays(p)+1:
                return p+(j,)+w
        return super().successor(i)

    def previous(self, i):
        o = self.ordinary
        for p, k, z, t in self._cuts(i):
            w = o.previous(z)
            clock, margin = o.summary(w)
            j = k-o.run(w)-o.stays(w)-1+clock-t
            if margin < j:
                return p+(j,)+w
        return super().previous(i)

    def match(self, i):
        o = self.ordinary
        for p, k, z, t in self._cuts(i):
            w = o.match(z)
            clock, _ = o.summary(w)
            j = k+o.run(z)+o.stays(z)+o.unmatch(w)[1]+clock-t
            if j <= self.stays(p)+1:
                return p+(j,)+w
        return super().match(i)

    def unmatch(self, i):
        if i and i[-1] < 3:
            o = self.ordinary
            for p, k, z, t in self._cuts(i):
                w, cost = o.unmatch(z)
                clock, margin = o.summary(w)
                j = k-o.run(w)-o.stays(w)-cost+clock-t
                if margin < j:
                    return p+(j,)+w, cost
        return super().unmatch(i)

    def advance(self, i, head):
        o = self.ordinary
        for p, k, z, _ in self._cuts(i, 1):
            t, initial = o.summary(z+(head,))
            if initial >= k:
                continue
            w, side = o.advance(z, head)
            u, _ = o.summary(w+(side,))
            j = k+o.cost(z, head)+u-t
            if j <= self.stays(p)+1:
                return p+(j,)+w, side
        return super().advance(i, head)

    def retreat(self, i, head):
        o = self.ordinary
        for p, k, z, _ in self._cuts(i, 1):
            t, initial = o.summary(z+(head,))
            if initial >= k:
                continue
            w, side = o.retreat(z, head)
            u, final = o.summary(w+(side,))
            j = k-o.cost(w, side)+u-t
            if final < j:
                return p+(j,)+w, side
        return super().retreat(i, head)


class Local(Lifts, Translated):
    """Use actual ancestral clocks as margins. No local table is required."""

    def __init__(self, suffixes, limit=None, cache_size=None):
        if limit is not None and (type(limit) is not int or limit < 2):
            raise ValueError("local suffix limit must be at least two")
        super().__init__(suffixes, cache_size)
        self.limit = limit
        self.ordinary = self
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
