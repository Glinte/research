"""Finite diagonal pulse histories and the inverse tree of a cyclic divider."""


def rotate_history(word):
    """Advance one rank along a diagonal of pulses. The origin pulse is included."""
    if not word or word[0] != 1 or any(b not in (0, 1) for b in word):
        raise ValueError("a binary history starting with a pulse is required")
    total = 0
    out = []
    for b in word:
        total = (total+b) % 4
        out.append(int(total == 1))
    return tuple(out)


def forward(ring):
    """Decrement each digit following an old digit equal to one, cyclically."""
    return tuple((x-(ring[i-1] == 1)) % 4 for i, x in enumerate(ring))


def preimages(ring):
    """Enumerate all zero, one or two cyclic preimages."""
    for first in (0, 1):
        bit = first
        out = []
        for digit in ring:
            out.append((digit+bit) % 4)
            bit = int(out[-1] == 1)
        if bit == first:
            yield tuple(out)


def to_history(ring):
    """Recover the origin pulse history of a ring hitting zero at positive depth."""
    original = ring
    out = []
    while any(ring):
        out.append(int(ring[-1] == 1))
        ring = forward(ring)
        if len(out) >= 4**len(original):
            raise ValueError("ring does not reach zero")
    if not out:
        raise ValueError("positive depth required")
    return tuple(reversed(out))


def to_ring(word, width):
    """Map a history fixed after width ranks to its inverse-tree node."""
    if type(width) is not int or width < 1:
        raise ValueError("positive width required")
    origin = tuple(word)
    ring = []
    for _ in range(width):
        ring.append(sum(word) % 4)
        word = rotate_history(word)
    if word != origin:
        raise ValueError("history does not repeat after the specified width")
    return tuple(ring)


def basin(width):
    """Yield (depth, ring) for the positive-depth part of the zero basin."""
    if type(width) is not int or width < 1:
        raise ValueError("positive width required")
    stack = [(1, (1,)*width)]
    while stack:
        depth, ring = stack.pop()
        yield depth, ring
        stack.extend((depth+1, x) for x in preimages(ring))


def gap_bound(length, first_in_run=False):
    """Lower bound on the gap ending a diagonal across length edges."""
    if type(length) is not int or length < 1:
        raise ValueError("positive diagonal length required")
    return max(4, 6*length-(2 if first_in_run else 5))
