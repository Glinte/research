"""Repeated covers of slices and the variant scanning cuts in descending order."""

from functools import cached_property

from rank_cover import Cover, contacts, finished, step


class Descending(Cover):
    """Use one strictly later contact per cut, from the highest rank down."""

    def __init__(self, margin=2, *, rises=False):
        super().__init__(margin)
        self.rises = rises

    def _cover(self, x, ticks, target):
        source = x
        cuts = range(len(x)-self.margin, self.margin-1, -1)
        if not cuts:
            yield
            part = self._single(x)
            self.cache.setdefault(x, [part])
            return part
        result = None
        for j in cuts:
            yield
            part = self._single(x)
            if (ticks > 1 and not finished(part.end, target)
                    and part.end[j]-part.end[j-1] >= 2):
                part = yield from self._split(x, j, ticks, target)
            result = part if result is None else result.then(part)
            x = part.end
            ticks -= part.ticks
            if x[j]-x[j-1] <= 1 and j == self.margin:
                # The last cut may insist on a D. A joined run is short.
                while self.rises and x[j] == x[j-1]:
                    if not ticks or finished(x, target):
                        return result
                    yield
                    extra = self._single(x)
                    result = result.then(extra)
                    x = extra.end
                    ticks -= 1
                self.cache.setdefault(source, [result])
                return result
            if not ticks or finished(x, target):
                return result
            assert x[j]-x[j-1] <= 1
        raise AssertionError("an unclipped cover must end at the last cut")


def links(masks, start, stop, margin, *, descending=False, rise_masks=None):
    """End time of the first cover from each time t, or -1 on a boundary hit.

    The slice uses Python indices [start, stop). Mask t is read *after*
    the sweep from t to t+1. The input is a finite list of ticks.
    """
    if not (0 <= start < stop and margin >= 1 and stop-start >= 2*margin):
        raise ValueError("the slice must contain a nonempty contact band")
    if rise_masks is not None and not descending:
        raise ValueError("rise masks require descending order")
    cuts = range(stop-margin, start+margin-1, -1)
    exterior = (1 << start) | (1 << stop)
    ends = [-1]*(len(masks)+1)
    never = len(masks)+1
    latest = [never]*len(cuts)
    for t in range(len(masks)-1, -1, -1):
        mask = masks[t]
        if mask & exterior:
            latest = [never]*len(cuts)
            continue
        if rise_masks is not None:
            mask = rise_masks[t]
        for i, j in enumerate(cuts):
            if mask & (1 << j):
                # The next cut must use a later tick. Its entry is still old.
                if descending and i+1 < len(cuts):
                    latest[i] = latest[i+1]
                else:
                    latest[i] = t+1
        s = latest[0] if descending else max(latest)
        if s < never:
            ends[t] = s
    return ends


def depths(ends):
    """Maximum r at each origin with r previous and r+1 following full covers."""
    incoming = [0]*len(ends)
    outgoing = [0]*len(ends)
    for t, s in enumerate(ends):
        if s != -1:
            incoming[s] = max(incoming[s], incoming[t]+1)
    for t in range(len(ends)-1, -1, -1):
        if ends[t] != -1:
            outgoing[t] = 1+outgoing[ends[t]]
    return [min(left, right-1) for left, right in zip(incoming, outgoing)]


class Lap:
    """Offline measurements from a literal packed lap, including all sweeps."""

    def __init__(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("need a positive width")
        self.n = n
        self.rows = []
        self.masks = []
        x = (0,)*n
        while True:
            self.rows.append(x)
            x = step(x)
            self.masks.append(contacts(x))
            if x[-1] == 0:
                break

    @cached_property
    def rise_masks(self):
        """Cuts across which the upper particle has just advanced."""
        return [sum(1 << i for i in range(1, self.n) if x[i]-x[i-1] == 1)
                for x in self.rows[1:]] + [0]

    def margins(self, start, stop, b, *, descending=False, rises=False):
        """Maximum repeated-cover depth of each eligible normalized row."""
        if stop > self.n:
            raise ValueError("slice outside the packed row")
        ends = links(self.masks, start, stop, b, descending=descending,
                     rise_masks=self.rise_masks if rises else None)
        result = {}
        for x, r in zip(self.rows, depths(ends)):
            if r < 0:
                continue
            u = tuple(v-x[start] for v in x[start:stop])
            result[u] = max(r, result.get(u, -1))
        return result

    def maxima(self, b, rounds, *, descending=False, rises=False):
        """Largest number of distinct origins over ranges at each requested r."""
        result = {r: (0, None) for r in rounds}
        for w in range(2*b, self.n+1):
            for i in range(self.n-w+1):
                rows = self.margins(i, i+w, b, descending=descending, rises=rises)
                for r in result:
                    count = sum(d >= r for d in rows.values())
                    if count > result[r][0]:
                        result[r] = (count, (i, i+w))
        return result
