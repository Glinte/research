"""Binary transport on the inverse Snaperz rule at density one.

S shifts a sequence LEFT. F is the inverse rule on the full line or ring.
F E(b) = S^(-21) E(S^4 b). One 57-cell word encodes eleven bits.
"""

from itertools import product


PAIRS = (
    ("400200", "500100"),
    ("112200", "212100"),
    ("30020", "12020"),
    ("2200", "3100"),
    ("310110", "410100"),
    ("201210", "112110"),
    ("2101", "3001"),
    ("30110", "40100"),
    ("212010", "312000"),
    ("12011", "20111"),
    ("3010", "4000"),
)
WORDS = tuple(tuple(tuple(map(int, row)) for row in pair) for pair in PAIRS)
CELLS = tuple((index, a, b) for index, (u, v) in enumerate(WORDS)
              for a, b in zip(u, v))
DRIVE = (0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1)


def shift(x, t):
    t %= len(x)
    return x[t:]+x[:t]


def encode(bits):
    bits = tuple(bits)
    if not bits or len(bits) % 11 or any(b not in (0, 1) for b in bits):
        raise ValueError("a positive multiple of eleven bits is required")
    return tuple(a for j, b in enumerate(bits) for a in WORDS[j % 11][b])


def decode(x):
    """Return (phase, bits), meaning x = S^phase E(bits)."""
    x = tuple(x)
    if not x or len(x) % 57:
        raise ValueError("whole 57-cell blocks required")
    for p in range(57):
        y = shift(x, -p)
        if any(y[j] not in (a, b) for j, (_, a, b) in enumerate(CELLS)):
            continue
        i = 0
        out = []
        while i < len(y):
            pair = WORDS[len(out) % 11]
            j = i+len(pair[0])
            out.append(pair.index(y[i:j]))
            i = j
        return p, tuple(out)
    raise ValueError("unrecognized phase")


def power(bits, t, phase=0):
    """Ring state at signed inverse time t within this invertible subsystem."""
    q, r = divmod(t, 19)
    bits = tuple(bits)
    if not bits:
        raise ValueError("nonempty data required")
    return shift(encode(shift(bits, 4*r-q)), phase-21*r)


def ring_period(bits):
    """Primitive inverse-ring period, from the least binary rotation period."""
    s = bytes(bits)
    if not s or len(s) % 11 or max(s) > 1:
        raise ValueError("a positive multiple of eleven bits is required")
    return 19*(s+s).find(s, 1)


def _symbol(site, offset=0):
    group, j = divmod(site, 57)
    i, a, b = CELLS[j]
    return 11*group+i+offset, (a, b)


def visits(bits, t, site, value=1, phase=0):
    """Count a site value over inverse times [0,t), using 19 cyclic sums."""
    if type(t) is not int or t < 0:
        raise ValueError("nonnegative time required")
    bits = tuple(bits)
    if not bits or len(bits) % 11 or any(b not in (0, 1) for b in bits):
        raise ValueError("a positive multiple of eleven bits is required")
    weight, result = sum(bits), 0
    q, remainder = divmod(t, 19)
    for r in range(19):
        at, (a, b) = _symbol(site+phase-21*r, 4*r)
        ticks = q+(r < remainder)
        laps, tail = divmod(ticks, len(bits))
        ones = laps*weight + sum(bits[(at-j) % len(bits)] for j in range(tail))
        result += (ticks-ones)*(a == value)+ones*(b == value)
    return result


def _flux(a, b):
    return a*(b == 0)-(a > 0)


def certificate():
    """Check all independent choices in each local equation, across joins too."""
    assert len(CELLS) == 57
    assert all(len(u) == len(v) and u != v for u, v in WORDS)
    allowed = [{a, b} for i, a, b in CELLS]
    for d in range(1, 57):
        assert any(not (a & b) for a, b in zip(allowed, shift(allowed, d)))
    checks = 0
    for j in range(57):
        cells = [_symbol(s) for s in (j-1, j, j+1)]+[_symbol(j-21, 4)]
        indices = sorted({i for i, pair in cells})
        for bits in product(range(2), repeat=len(indices)):
            assignment = dict(zip(indices, bits))
            a, b, c, target = (pair[assignment[i]] for i, pair in cells)
            assert b + _flux(a, b) - _flux(b, c) == target
            checks += 1
    return checks
