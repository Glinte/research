"""A one-way mass flow for native pairs and its temporal Fuss packets."""

from controlled_peak import occupancies
from reflection_bridge import suffix_triangle
from snaperz import sweep


def physical(z):
    """Expand boxes into aligned good pairs."""
    if not z or any(len(box) != 2 or any(type(a) is not int or a < 0 for a in box)
                    for box in z):
        raise ValueError("nonempty list of nonnegative integer pairs required")
    return tuple(a for u, v in z for a in (2*u-int(u > 0), 2*v+int(u > 0)))


def boxes(x):
    """Compress an aligned ring, with no Catalan condition at its origin."""
    if not x or len(x) % 2 or any(type(a) is not int or a < 0 for a in x):
        raise ValueError("nonempty even occupancy word required")
    z = tuple(((a+1)//2, b//2) for a, b in zip(x[::2], x[1::2]))
    if physical(z) != tuple(x):
        raise ValueError("aligned good pairs required")
    return z


def send(box, arrival):
    """The old first entry leaves. Only the right neighbor supplies mass."""
    u, v = box
    if u+v == 0:
        a = 0
    elif arrival:
        a = v+1
    else:
        a = int(not u and v > 0)
    return a, v+arrival-a


def flow(z):
    """One inverse update and a one-cell left shift."""
    return tuple(send(pair, z[(i+1) % len(z)][0]) for i, pair in enumerate(z))


def predecessors(z):
    """All preimages in box coordinates via two one-bit scans."""
    physical(z)
    result = []
    for first in (0, 1):
        bit = first
        movers, waiting = [], []
        for a, b in z:
            right = (1-bit)*b if a == 0 else (bit*(b+1) if a == 1 else b+1)
            movers.append(right)
            waiting.append(a+b-right)
            bit = int(right > 0)
        if bit == first:
            result.append(tuple(zip(movers[-1:]+movers[:-1], waiting)))
    return tuple(result)


def isolated(w):
    """Send an isolated 2-Dyck burst. Output times include two ticks of delay."""
    w = tuple(w)
    arrivals = occupancies(a for b in w for a in (b, b))
    box, times = (0, 0), []
    for t, n in enumerate(arrivals, 1):
        box = send(box, n//2)
        times.extend([t]*box[0])
    if box[1] or len(times) != len(w):
        raise AssertionError("burst did not drain")
    return tuple(times)


def packets(z):
    """Stationary holes and one temporal packet at each occupied interval."""
    x = physical(z)
    n = len(x)
    if sum(x) >= n:
        raise ValueError("strictly subcritical ring required")
    y, stream = z, []
    for _ in range(2*n):
        stream.append(y[0][0])
        y = flow(y)
    return read_packets(stream)


def read_packets(stream):
    """Read the entire coding from 4d consecutive outputs of box zero.

    The input is promised to come from a subcritical ring of d boxes.
    """
    if not stream or len(stream) % 4 or any(type(a) is not int or a < 0 for a in stream):
        raise ValueError("4d nonnegative outputs required")
    n = len(stream)//2
    height = minimum = 0
    holes = []
    for t, u in enumerate(stream):
        height += 2*u-1
        if height < minimum:
            minimum = height
            if t >= n:
                holes.append(t-n)
    if not holes:
        raise ValueError("missing subcritical hole")
    holes = tuple(holes)
    packets = {}
    for hole, following in zip(holes, holes[1:]+(holes[0]+n,)):
        size = following-hole-1
        if size:
            a = (hole+1) % n
            packets[a] = tuple(j for j in range(size) for _ in range(stream[a+j]))
    return holes, packets


def assemble(d, holes, packets):
    """Recover the initial boxes from the entire packet data."""
    if type(d) is not int or d < 1:
        raise ValueError("positive number of boxes required")
    n = 2*d
    x = [None]*n
    for i in holes:
        if type(i) is not int or not 0 <= i < n or x[i] is not None:
            raise ValueError("invalid or duplicate hole")
        x[i] = 0
    if None not in x:
        if packets:
            raise ValueError("packets overlap the holes")
        return boxes(x)
    if 0 not in x:
        raise ValueError("at least one hole required")
    empty = {i for i in range(n) if x[i] == 0}
    for a, w in packets.items():
        if type(a) is not int or not 0 <= a < n or (a-1) % n not in empty:
            raise ValueError("each packet must start after a hole")
        block = suffix_triangle(occupancies(b for c in w for b in (c, c)))
        for _ in range(a):
            block = sweep(block)
        for j, v in enumerate(block):
            i = (a+j) % n
            if x[i] is not None:
                raise ValueError("packets overlap each other or a hole")
            x[i] = v
    if None in x:
        raise ValueError("every site needs a packet or a hole")
    return boxes(x)
