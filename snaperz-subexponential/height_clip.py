"""When a whole prefix of a capped inverse sweep can be clipped to its suffix.

The m heights of the prefix are initially zero. Vertices 0 and n, the
two external heights, are omitted. See height-clip.md.
"""

from depth_layers import capped_inverse

# Proven complete for k>=2 by height_clip_check.cpp.
CLOCKS = {
    2: {2: 5, 3: 5, 4: 10, 7: 40, 11: 160, 12: 160,
        15: 160, 16: 160, 19: 320, 23: 640},
    3: {3: 6, 4: 12, 8: 24},
    4: {4: 13, 8: 52},
    5: {8: 28},
    6: {8: 29, 24: 580},
    7: {8: 30, 16: 60, 24: 120, 32: 240, 40: 960},
    8: {8: 31},
    9: {16: 256},
    11: {16: 460},
    13: {16: 464},
    14: {16: 465},
    15: {16: 466},
    16: {16: 467},
}


def free(u, k):
    """Update with fixed right height k."""
    return tuple(b if a == b+1 else a if b == k or b == c+1 else b+1
                 for a, b, c in zip((0,)+u, u, u[1:]+(k,)))


def clip(u, s):
    """Clip to the first height s after u."""
    return tuple(min(b, s+len(u)-i) for i, b in enumerate(u))


def obstruction(u, k, fixed=None):
    """Return a witnessing height after u, or None for a good step."""
    for i, (a, b, c) in enumerate(zip((0,)+u, u, u[1:]+(k,))):
        d = len(u)-i
        s = b-d if fixed is None else fixed
        if s >= 0 and a < s+d <= b < k and b != c+1:
            return s
    return None


def drive(z, k, floor):
    """Sweep a suffix with its first height gated at the prescribed floor."""
    if not z:
        return ()
    y = capped_inverse(z, k)
    b = z[0]
    return (b if b < floor else y[0] or floor,)+y[1:]


def clock(m, k):
    """Return all suffix instructions for a clipping clock."""
    if m < 1 or k < 1:
        raise ValueError('positive prefix length and height required')
    h = (1 << m.bit_length()) if k == 1 else CLOCKS.get(k, {}).get(m)
    if not h:
        raise ValueError('no clipping clock')
    u = (0,)*m
    word = []
    for _ in range(h):
        assert obstruction(u, k) is None
        word.append(u[-1])
        u = free(u, k)
        assert any(u) or len(word) == h
    assert not any(u)
    return tuple(word)


def count(n, m, k):
    """Capped period at width n and visits to terminal one."""
    if n <= m:
        raise ValueError('prefix too long')
    word = clock(m, k)
    if n == m+1:
        return len(word), word.count(0)
    z = (0,)*(n-1-m)
    t = v = 0
    while True:
        for a in word:
            v += z[-1] == 0
            z = drive(z, k, a)
        t += len(word)
        if not any(z):
            return t, v
