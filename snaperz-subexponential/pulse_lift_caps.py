"""Prefix sections at a depth cap, with a finite all-cap classification.

A word x starts at height base and ends at zero. Its height changes
by a-1 at each cell a and stays between zero and cap.
"""

from dataclasses import dataclass

from depth_layers import capped_inverse


def heights(x, cap, base=0):
    h = [base]
    for a in x:
        if type(a) is not int or a < 0:
            raise ValueError("nonnegative integer occupancies required")
        h.append(h[-1]+a-1)
    if min(h) < 0 or max(h) > cap or h[-1]:
        raise ValueError("word violates its height boundaries")
    return tuple(h)


def occupancies(h):
    return tuple(1+b-a for a, b in zip(h, h[1:]))


def step(x, cap, base=0):
    """Capped A, allowing an initial height for computing the tail."""
    y = list(x)
    h = base
    for i in range(len(x)-1):
        a, b = y[i], y[i+1]
        if a == 1:
            retain = int(h+b > cap)
            y[i], y[i+1] = 1+b-retain, retain
        elif a > 1:
            y[i], y[i+1] = a-1, b+1
        h += y[i]-1
    return tuple(y)


def erode(x, cap):
    y = step(x, cap)
    b = y[-1] if y else 0
    return (y[:-1] if b else y), b


def inverse_prefix(r, cap):
    """U_r, the unique capped word with r consecutive erasures."""
    h = ()
    for _ in range(r-1):
        h = capped_inverse(h+(0,), cap)
    return occupancies((0,)+h+(0,)) if r else ()


def next_record(bits, cap):
    """Insert a singleton on the right of a deletion history."""
    queue = (1,)
    out = bytearray(bits)
    for t, b in enumerate(bits):
        queue, out[t] = erode((1,)*b+queue, cap)
        if not queue:
            break
    return bytes(out)


def horizon(cap):
    """Lengths of the finite certificates, including one unrestricted case."""
    return {2: 180, 3: 60, 4: 120, 5: 1760, 6: 550, 7: 60, 8: 70,
            9: 260, 10: 175, 11: 470, 12: 320}.get(cap, 460)


def certificate(cap):
    """Return all kernels via the first repeated record, for cap>=2."""
    if type(cap) is not int or cap < 2:
        raise ValueError("use cap>=2 for the finite certificate")
    width, data, seen, found = 0, bytes(horizon(cap)), {}, {}
    while data not in seen:
        if width >= 80:
            raise AssertionError("no repeat within the claimed bound")
        seen[data] = width
        if width:
            start = data.find(b'\x01')
            assert start >= 0
            end = data.find(b'\x00', start)
            if end < 0:
                end = len(data)
            if end-start == width:
                assert end < len(data)
                found[width] = start+1
            else:
                assert end < len(data) and end-start < width
        data = next_record(data, cap)
        width += 1
    assert seen[data] > 0
    return seen[data], width, found


def contact(r, cap):
    """First erasure time if r is a kernel, otherwise zero."""
    if any(type(a) is not int or a <= 0 for a in (r, cap)):
        raise ValueError("positive width and cap required")
    if cap == 1:
        low = r & -r
        return low if not (r+low) & (r+low-1) else 0
    if r in (1, 2, 3):
        return (1, 2, 1)[r-1]
    if r == 4:
        return 5 if cap == 2 else 6
    if r == 8:
        return {2: 0, 3: 14, 4: 41}.get(cap, 16)
    if r == 16:
        return {2: 143, 7: 38, 9: 232, 11: 434}.get(cap, 436 if cap >= 13 else 0)
    return 0


@dataclass(frozen=True)
class Visit:
    tail: tuple
    steps: int
    terminals: int


def first_return(r, u, cap):
    """Return of (1,)*r+u to that prefix. Count terminal ones in (0,t]."""
    length = contact(r, cap)
    if not u or not length:
        raise ValueError("nonempty tail and a prefix kernel required")
    heights(u, cap)
    visits = 0
    v = u
    for _ in range(length-1):
        v = step(v, cap)
        visits += v[-1]

    c, z = v[0], v[1:]
    d = max(0, r+c-cap-1)
    idle = 2*r-1-d
    for _ in range(idle):
        z = step(z, cap, c-1)
        if z:
            visits += z[-1]

    y = (0,)+z
    for b in reversed(range(c)):
        y = step((y[0]+1,)+y[1:], cap, b)
        visits += y[-1]
    return Visit(y, length-1+idle+c, visits)
