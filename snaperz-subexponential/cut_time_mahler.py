"""Binary Mahler degree and future growth in the base-four divider."""

from dataclasses import dataclass
from math import gcd

from divider_order import _output, _planes, _repeat, pulses


def _check(p, word):
    if (type(p) is not int or p <= 0 or p & (p-1)
            or type(word) is not int or word <= 0 or word.bit_length() > p):
        raise ValueError("need a nonempty pulse set on a power-of-two lap")


def valuation(p, word):
    """Multiplicity at one over F2, with time zero in the low bit."""
    _check(p, word)
    v = 0
    while p > 1:
        p //= 2
        high = word >> p
        low = word ^ (high << p)
        if low == high:
            word = low
            v += p
        else:
            word = low ^ high
    return v


def pulse_period(p, word):
    """Primitive pulse period, even if the state lap is longer."""
    degree = p-1-valuation(p, word)
    return 1 << degree.bit_length()


def preview(p, word):
    """Number of pulses in each new phase, indexed by the initial physical digit."""
    _check(p, word)
    m = word.bit_count()
    if m % 2:
        return (p,)*4
    planes = _planes(p, word)
    if m % 4:
        odds = planes[0].bit_count()
        return odds, p-odds, odds, p-odds
    return tuple(_output(b, *planes).bit_count() for b in range(4))


def grow(z):
    """Append digits until the slot period increases, in at most v+1 digits."""
    z = tuple(z)
    for p, word in pulses(z):
        pass
    out = list(z)
    while word.bit_count() % 4 == 0:
        planes = _planes(p, word)
        choices = [(_output(b, *planes), b) for b in range(4)]
        word, b = min(choices, key=lambda x: valuation(p, x[0]))
        out.append(b)
    return tuple(out)+(0,)


@dataclass(frozen=True)
class Sort:
    """One lifted period with pulse times sorted by the residue selecting them."""

    times: tuple

    @property
    def parity(self):
        """Counts two levels later modulo two, in cumulative residue order."""
        b = c = 0
        for j, t in enumerate(self.times):
            b ^= t & j & 1
            c ^= t & (j >> 1) & 1
        return b ^ c, c, b ^ c, c

    @property
    def histogram(self):
        """Exact counts in cumulative residue order."""
        hist = [0]*4
        t = 0
        for j, s in enumerate(self.times):
            hist[j % 4] += s+1-t
            t = s+1
        hist[0] += 4*len(self.times)-t
        return tuple(hist)


def odd_sort(p, word, digit=3):
    """Assume odd count on a lap p>=8. Use p pulses for the next two ranks."""
    _check(p, word)
    if p < 8 or not word.bit_count() % 2:
        raise ValueError("need odd count and period at least eight")
    if type(digit) is not int or not 0 <= digit < 4:
        raise ValueError("invalid initial digit")
    order = [[] for _ in range(4)]
    odd = word.bit_count() % 4
    c = t = 0
    for byte in word.to_bytes(p//8, "little"):
        for i in range(8):
            row = (digit-3-c)*odd % 4
            order[row].append(row*p+t)
            c += byte >> i & 1
            t += 1
    return Sort(tuple(s for part in order for s in part))


def next_jump(p, word, bound=None):
    """All extensions reaching the first quadrupling with only doublings before.

    Return one representative per prefix orbit. Prefix state is supplied by
    its lap and last pulses. If bound is given, stop before a longer extension.
    """
    _check(p, word)
    if p < 4:
        raise ValueError("need period at least four")
    steps = valuation(p, word)
    if bound is not None and steps+1 > bound:
        return
    stack = [(p, word, ())]
    while stack:
        p, w, z = stack.pop()
        if len(z) == steps:
            yield z+(0,)
            continue
        if w.bit_count() % 4 != 2:
            continue
        if not preview(p, w)[0] % 4:
            continue
        n, v, _ = _repeat(p, w)
        planes = _planes(n, v)
        for b in (1, 0):
            stack.append((n, _output(b, *planes), z+(b,)))


def bound_after(p, word, digits):
    """Upper bound on slot period after appending the given number of digits."""
    _check(p, word)
    if type(digits) is not int or digits < 0 or p < 4:
        raise ValueError("need nonnegative additional length and period >= 4")
    if not digits:
        return p
    if gcd(4, word.bit_count()) == 4:
        return p if digits == 1 else p << digits
    debt = valuation(p, word)
    return p << (digits+int(digits > debt and digits != debt+2))


def reduced(z):
    """Report each state lap and just one primitive period of its final pulses."""
    p = h = w = 1
    yield p, h, w
    for b in z:
        if type(b) is not int or not 0 <= b < 4:
            raise ValueError("base-four digits required")
        n, v, _ = _repeat(h, w)
        pulse = _output(b, *_planes(n, v))
        h = pulse_period(n, pulse)
        w = pulse & ((1 << h)-1)
        p = max(p, n)
        yield p, h, w
