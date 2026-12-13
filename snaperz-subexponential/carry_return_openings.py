"""Transfer labels under the two sweep orders, using one-based labels."""

from itertools import accumulate

from snaperz import sweep


def scan(row):
    """B uses inverse physical gates in increasing site order."""
    row = list(row)
    for i in range(1, len(row)):
        if row[i-1] and row[i]:
            row[i-1] += 1
            row[i] -= 1
        elif row[i-1]:
            row[i-1], row[i] = 1, row[i-1]-1
    return tuple(row)


def peel(v):
    """Return y,z for v=P(y)||z, allowing a deficient tail z."""
    for m, mass in enumerate(accumulate(v), 1):
        if mass == m:
            if m == 1:
                return (), v[1:]
            return (v[0]-1,)+v[1:m-1], v[m:]
    raise ValueError("no initial prime")


def wrap(y):
    return (y[0]+1,)+y[1:]+(0,) if y else (1,)


def retime(row):
    """S in carry-return-openings.md."""
    if not row:
        return ()
    v, z = peel(row)
    return wrap(retime(scan(v))) + retime(z)


def transfers(before, after, edge):
    """Pairs (threshold, signed label) for one edge, positive going left."""
    i = edge
    h = sum(before[:i])-i
    k = sum(after[:i])-i
    events = []
    for level in range(min(h, k), max(h, k)):
        mass = h+i
        for j in range(i+1, len(before)+1):
            mass += before[j-1]
            if mass-j <= level:
                events.append((level, j if h < k else -j))
                break
    return events if h < k else events[::-1]


def length(v):
    """Number of left transfers until a zero on the right."""
    for j, a in enumerate(v):
        if a < 2:
            return 2*j+a
    raise ValueError("expected right mass no greater than width")


def run(row, edge):
    """Compute one block by independent powers, returning labels and endpoint."""
    u, v = row[:edge], row[edge:]
    if not u or not v or not scan(u)[-1] or not v[0]:
        raise ValueError("no opening moves left at this edge")
    labels = []
    tails = []
    while v:
        y, z = peel(v)
        labels.append(edge+1+len(y))
        tails.append(z)
        v = scan(y)
    for _ in labels:
        u = scan(u)
        u = u[:-1]+(u[-1]+1,)
    out = list(u)
    for t, z in enumerate(reversed(tails), 1):
        for _ in range(t):
            z = scan(z)
        out.append(0)
        out.extend(z)
    return labels, tuple(out)


def injected(row, c, t):
    """K^t(row || c) from the deletion times, once the row has emptied."""
    if c < 1 or not row:
        raise ValueError("expected a nonempty Catalan row and a positive pile")
    x = retime(row)
    times = []
    for j in range(1, t+1):
        x = sweep(x)
        if x[-1]:
            times.append(j)
            x = x[:-1]
        if not x:
            break
    if x:
        raise ValueError("the eraser has not emptied")
    middle = [1+b-a for a, b in zip(times, times[1:])]
    return (2+t-times[-1], *reversed(middle), c-1+times[0])
