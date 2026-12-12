"""Dyadic families with large binary finite-difference loss in 14 ticks."""

from orbit_lift_flow import send

# Each edge reads one box to the left. Reverse the assembled words for flow().
PROFILE = (0, 3, 3, 3, 9, 9, 13)
BLOCKS = (
    ("01000101110001011110010010010010", "10110100001111110011101011101101"),
    ("00100110111011110010010010010010", "10100001110011111101011101101101"),
    ("01000100110001011110010010010010", "10110100001110010011101011101101"),
    ("00100110001011110010010010010010", "10100001110010011101011101101101"),
)


def verify_blocks():
    """Replay each temporal edge and exclude all 13 intermediate visits."""
    for e, f in BLOCKS:
        drive = PROFILE
        missed = set()
        for a, b in zip(map(int, e), map(int, f), strict=True):
            box = (1-a, a)
            out = []
            for t in range(14):
                out.extend([t]*box[0])
                box = send(box, drive.count(t))
                if sum(box) != 1:
                    missed.add(t+1)
            if box != (1-b, b):
                return False
            drive = tuple(out)
        if drive != PROFILE or missed != set(range(1, 14)):
            return False
    return True


def _bits(word):
    word = tuple(word)
    n = len(word)
    if not n or n & (n-1) or any(a not in (0, 1) for a in word):
        raise ValueError("a binary word of power-of-two length is required")
    return word


def valuation(word):
    """Multiplicity at x=1 over F_2, capped by the word length."""
    w = _bits(word)
    val = 0
    while len(w) > 1:
        m = len(w)//2
        if w[:m] == w[m:]:
            val += m
            w = w[:m]
        else:
            w = tuple(a^b for a, b in zip(w[:m], w[m:]))
    return val + 1-w[0]


def construct(c, d):
    """Initial and final binary rows, in the orientation of orbit_lift_flow."""
    c, d = _bits(c), _bits(d)
    if len(c) != len(d) or len(c) < 2:
        raise ValueError("equal lengths of at least two are required")
    a = tuple(1-x for x in c)+c
    b = tuple(1-x for x in d)+d
    indices = tuple(((0, 3), (2, 1))[u][v] for u, v in zip(a, b))
    return tuple(tuple(int(x) for i in reversed(indices) for x in reversed(BLOCKS[i][side]))
                 for side in (0, 1))
