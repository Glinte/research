"""Random access from four symbols per peak of each nonfinal gap walk.

The index assumes the input words describe a packed lap or several
complete copies. It checks the lengths and the anchor at the origin,
without certifying the entire orbit.
"""

from functools import cache

from arithmetic_return_family import inverse_sweep
from gap_walks import support_peaks
from local_history_words import Words


def encode(n):
    """Literal reference encoder. The consumer needs no numerical clocks."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    x = (n,)+(0,)*(n-1)
    rows = []
    while not rows or x[0] != n:
        rows.append(x)
        x = inverse_sweep(x)
    result = []
    for points in support_peaks(n, rows)[:-1]:
        stream = []
        for j, (s, h, tag) in enumerate(points):
            t, g, prev = points[j-1]
            if j == 0:
                t -= 2*len(rows)
            same = tag == prev == "S" and s == t+2 and h == g
            stream.append("R" if same else tag)
        result.append("".join(stream))
    return result


class Peaks:
    def __init__(self, words, streams):
        self.w = w = words
        self.streams = list(streams)
        self.n = n = len(streams)+1
        self.length = [w.size[s] for s in streams]

        @cache
        def count(s):
            # Number of upper valleys and length of the trailing O string.
            if not s:
                return 0, 0
            if not w.children[s]:
                label = w.value[s]
                if label not in ("S", "R", "T", "O"):
                    raise ValueError("unknown letter")
                return int(label != "O")+int(label == "S"), int(label == "O")
            a, b = w.children[s]
            x, u = count(a)
            y, v = count(b)
            return x+y, v if y else u+v

        self.count = count
        self.shift = []
        for i, s in enumerate(streams):
            if not s or w.at(s, 0) not in ("S", "R"):
                raise ValueError("missing shared initial peak")
            self.shift.append(1+int(w.at(s, 0) == "S"))
            total = count(s)[0]
            if i+2 < n and total != self.length[i+1]:
                raise ValueError("inconsistent next length")
        self.period = count(streams[-1])[0] if streams else 1
        self.length.append(self.period)

    @classmethod
    def from_strings(cls, streams):
        w = Words()
        return cls(w, [w.build(word) for word in streams])

    def _prefix(self, s, end):
        """Counts through the first end letters, without modifying the grammar."""
        slots = skipped = 0
        while end:
            if end < self.w.size[s]:
                a, b = self.w.children[s]
                if end <= self.w.size[a]:
                    s = a
                    continue
                end -= self.w.size[a]
                s, part = b, a
            else:
                end, part = 0, s
            add, run = self.count(part)
            skipped = run if add else skipped+run
            slots += add
        return slots, skipped

    def time(self, i, k):
        """Inverse sweep time of peak k on walk i (walks numbered from 1)."""
        if not (1 <= i <= self.n and 0 <= k < self.length[i-1]):
            raise IndexError("invalid peak")
        delta = 0
        for j in range(i-1, self.n-1):
            slots, skipped = self._prefix(self.streams[j], k+1)
            k = slots-self.shift[j]
            delta += skipped
        return k+delta

    def peak(self, i, k):
        """Layer time and vertex of the peak."""
        t = self.time(i, k)
        u = 0 if not k else self.period-self.time(i, self.length[i-1]-k)
        return t+u, self.n+t-u

    def mass(self, i, t):
        """Total in the first i physical sites at inverse time t."""
        if not 0 <= i <= self.n:
            raise IndexError("invalid cut")
        if i in (0, self.n):
            return i
        t %= self.period
        m = self.length[i-1]
        lo, hi = 0, m
        while lo < hi:
            mid = (lo+hi)//2
            if self.time(i, mid) < t:
                lo = mid+1
            else:
                hi = mid
        reflected = self.period-self.time(i, m-lo) if lo else 0
        return self.n+t-reflected

    def row(self, t):
        prefix = [self.mass(i, t) for i in range(self.n+1)]
        return tuple(b-a for a, b in zip(prefix, prefix[1:]))

    def stats(self):
        """Use a primitive packed input for this readout."""
        p = self.period
        bit = int(p % 2 == 0 and self.mass(self.n-1, p//2) == self.n-1)
        return dict(period=p, epsilon=bit, pulses=(1+bit)*p-self.n+1)
