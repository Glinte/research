"""An ordinary feedback register in the two even sectors. See frontier-native.md."""

from functools import cache

from frontier_counter import pad, require, trim
from snaperz import sweep


# The register index is 2*a+b.
SHAPES = (
    (2, 0, 2, 1, 3, 0, 2, 0, 2, 0, 2),
    (2, 0, 2, 1, 1, 1, 1, 1, 1, 3, 1),
    (2, 0, 2, 0, 4, 0, 0, 3, 1, 1, 1),
    (2, 0, 2, 0, 4, 0, 2, 0, 4),
)

# Consecutive zero runs surround single positive letters.
SWAP = (5240703, 643833, 48119, 6201949)
XOR = (11627904, 951910, 547846, 9836062)
EXCHANGE = (
    8112671, 336613674888, 143349136322, 2195729306, 1194936,
    286498378034, 692223596, 1546498572, 11026318621, 1575064692776,
    3353661777168, 308497088124, 23145267881, 4740250,
)


def letters(delays, bit=0):
    if delays == EXCHANGE:
        return (2+2*bit,) + (2,)*11 + (4-2*bit,)
    return (2,)*3


@cache
def advance(z, delay):
    """Certify the small controller orbit, then skip the zero run."""
    y = pad(z)
    require(12 <= len(y) <= 16)
    states = []
    for _ in range(1000):
        states.append(y)
        y = sweep(y)
        if y == states[0]:
            return trim(states[4*delay % len(states)])
    raise AssertionError("unrecognized controller orbit")


def scan(z, a):
    """Read one positive tape letter at spacing zero."""
    require(a in (2, 4))
    y = (0,) + pad(z) + (0,)*(a-1)
    for _ in range(a):
        y = sweep((1+y[0],) + y[1:])
    for _ in range(3):
        y = sweep(y)
    return trim(sweep(y[1:])), y[0]


def execute(register, delays, bit=0):
    z = SHAPES[register]
    out = []
    for delay, a in zip(delays[:-1], letters(delays, bit), strict=True):
        z, b = scan(advance(z, delay), a)
        out.append(b)
    return SHAPES.index(advance(z, delays[-1])), tuple(out)


@cache
def verify():
    """Check all sixteen instructions and the unique gap in each tape."""
    for i, z in enumerate(SHAPES):
        a, b = divmod(i, 2)
        require(len(pad(z)) == 14 and not z[0] % 2)
        for u, v in zip(z[1::2], z[2::2], strict=True):
            require((u == 0 and not v % 2) or (u % 2 and v % 2))
        require(execute(i, SWAP) == (2*b+a, letters(SWAP)))
        require(execute(i, XOR) == (2*(a ^ b)+b, letters(XOR)))
        for x in range(2):
            require(execute(i, EXCHANGE, x) == (2*x+b, letters(EXCHANGE, a)))
    marker = SWAP[1]
    require(SWAP[1:-1].count(marker) == 1)
    for t in (XOR, EXCHANGE):
        require(marker not in t[1:-1])
    for t in (SWAP, XOR, EXCHANGE):
        require(min(t) > 0 and min(t[0], t[-1]) > marker)
    return True


def encode(taps, state):
    """Return the initial register and compressed tape for (B, tape, A)."""
    if len(state) < 3 or len(taps)+1 != len(state):
        raise ValueError("use r-1 taps and r>=3 state bits")
    if any(v not in (0, 1) for row in (state, taps) for v in row):
        raise ValueError("binary arguments required")
    tape = [(SWAP, 0)]
    for j, tap in enumerate(taps):
        if tap:
            tape.append((XOR, 0))
        if j+1 < len(taps):
            tape.append((EXCHANGE, state[j+1]))
    return 2*state[-1]+state[0], tape


def simulate(taps, state):
    """Use the ordinary instructions to read one full pass."""
    register, tape = encode(taps, state)
    out = []
    for delays, bit in tape:
        register, y = execute(register, delays, bit)
        if delays == EXCHANGE:
            out.append(y[0]//2-1)
    return (register % 2, *out, register//2)


def sizes(taps):
    """Physical width, single-pass duration and number of head blocks."""
    _, tape = encode(taps, (0,)*(len(taps)+1))
    length = sum(sum(t)+len(t)-1 for t, _ in tape)
    mass = sum(sum(letters(t)) for t, _ in tape)
    return 2*length+mass+14, 4*length+mass, length
