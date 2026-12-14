"""Count rows with prescribed relative motion of the clipped last-prime cut."""

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache

from arithmetic_return_family import inverse_sweep
from erasure_polynomials import records
from height_queue import singleton
from slice_clock import right
from snaperz import states
from terminal_word_series import Series


@dataclass(frozen=True)
class Profile:
    """One copy bit per row, one signed cut displacement per tick."""

    copies: tuple
    jumps: tuple

    def __post_init__(self):
        if len(self.copies) != len(self.jumps)+1 or any(
                b not in (0, 1) for b in self.copies):
            raise ValueError("one copy bit per observation required")
        for i, d in enumerate(self.jumps):
            if type(d) is not int or d < -1 or d < 0 and self.flip(i):
                raise ValueError("invalid cut displacement")

    @classmethod
    def from_cuts(cls, cuts):
        bits, positions = zip(*cuts)
        return cls(bits, tuple(q-p for p, q in zip(positions, positions[1:])))

    def flip(self, i):
        return self.copies[i] != self.copies[i+1]

    def removed(self, i):
        """Number of leading ones removed from the right input."""
        born = self.copies[i+1] and not self.copies[i]
        return max(0, self.jumps[i])+int(born)

    def needs(self):
        """How many leading sites suffice when testing earlier ticks backwards."""
        r = [1]
        for i, d in enumerate(self.jumps):
            r.append(2 if self.flip(i) else max(2, r[-1]+1-d))
        return r


def left_polynomial(profile):
    """The left input series divided by C. Use only finite deletion records."""
    ticks = len(profile.jumps)

    @lru_cache(None)
    def square(bits, i):
        if not i:
            return singleton(bits)
        return square(square(bits, i-1), i-1)

    def power(bits, d):
        # A map on h-bit words has transient < 2^h. For singleton
        # insertion every cycle length divides 2^h.
        bound = 1 << len(bits)
        if d >= bound:
            d = bound + d % bound
        for i in range(d.bit_length()):
            if d >> i & 1:
                bits = square(bits, i)
        return bits

    @lru_cache(None)
    def accept(bits):
        if not bits:
            return True
        d = profile.jumps[ticks-len(bits)]
        if (d < 0) != bool(bits[0]):
            return False
        return accept(power(bits[1:], d) if d > 0 else bits[1:])

    result = [0]*(ticks+1)
    for w, q in records(ticks).items():
        if accept(w):
            for i, c in enumerate(q):
                result[i] += c
    return tuple(result)


def _rewind(profile, needs, end, v, size):
    """Check all ticks before end, with only the required prefix of v."""
    for i in range(end-1, -1, -1):
        k = profile.removed(i)
        r = needs[i]
        if profile.flip(i):
            if size != 1-profile.copies[i+1]:
                return None
            size = k
            v = (1,)*min(k, r)
        else:
            if not v:
                return None
            w = inverse_sweep(v)
            down = profile.jumps[i] < 0
            if (w[0] == 1) != down:
                return None
            size += profile.jumps[i]
            v = ((1,)*min(k, r) + w[int(down):])[:r]
    return size if size or profile.copies[0] else None


def _forward(v, jumps):
    """No changes of copy are allowed in this suffix."""
    for d in jumps:
        k, v = right(v, d < 0)
        if not v or k != max(0, d):
            return False
    return True


def right_terms(profile):
    """Right input counts as a positive sum of z^e C^j."""
    jumps = profile.jumps
    needs = profile.needs()
    flips = [i for i in range(len(jumps)) if profile.flip(i)]
    if flips:
        j = flips[-1]+1
        end = (1,)*(1-profile.copies[j])
        if _forward(end, jumps[j:]):
            size = _rewind(profile, needs, j, end, len(end))
            if size is not None:
                return Counter({(size, 0): 1})
        return Counter()

    first = 1-profile.copies[0]
    shift = 0
    for j in range(len(jumps)-1, -1, -1):
        if jumps[j] >= needs[j]:
            # The earlier test sees only the ones to be removed at j.
            size = _rewind(profile, needs, j, (1,)*needs[j], jumps[j]+2)
            if size is None:
                return Counter()
            shift = size-2
            jumps = (0,)+jumps[j+1:]
            first = 1
            break

    if all(d <= 0 for d in jumps):
        # Head is a simple walk until the first release.
        balance = 0
        height = 1
        empty = not first
        for d in jumps:
            balance += 1 if d < 0 else -1
            height = max(height, 1-balance)
            empty = empty and balance > 0
        result = Counter({(shift+height, height+1): 1})
        if empty:
            result[shift, 0] += 1
        return result
    if all(d >= 0 for d in jumps):
        # Right drain walk. Each group consumes d releases and a wait.
        balance = 0
        height = 1
        for d in reversed(jumps):
            balance += 1
            height = max(height, 1+balance)
            balance -= d
        return Counter({(shift+sum(jumps)+height, height+1): 1})

    ranks = 1+sum(d+1 for d in jumps)
    result = Counter()
    for e in range(first, ranks+1):
        for v in states(e):
            if _forward(v, jumps):
                if e == ranks:
                    s = max(i for i, a in enumerate(v) if a)
                    result[e+shift, e-s+1] += 1
                else:
                    result[e+shift, 0] += 1
    return result


def series(profile):
    """Count all starting rows of each width, without specifying the cut origin."""
    result = Counter()
    terms = right_terms(profile)
    if terms:
        base = 1+profile.copies[0]
        for p, c in enumerate(left_polynomial(profile)):
            for (e, k), d in terms.items():
                result[base+p+e, k+1] += c*d
    return Series({term: c for term, c in result.items() if c}, None)
