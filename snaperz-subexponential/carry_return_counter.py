"""One integer per stage for finite and circular inverse Fuss sweeps."""


def gate(c, w, k):
    """Update a countdown and return the new value and outgoing mass."""
    if w:
        return k*w - (c > 0), c//k + (c > 0)
    return max(0, c-1), int(c > 0 and c % k == 0)


def scan(row, k, c=0):
    """Read site masses once and return the final state and shifted output."""
    z = []
    for w in row:
        c, a = gate(c, w, k)
        z.append(a)
    return c, tuple(z)


def circular(row, k):
    """All output mass words on this circumference, with the one-site shift."""
    if (type(k) is not int or k < 1 or not row
            or any(type(w) is not int or w < 0 for w in row)
            or k*sum(row) != len(row)):
        raise ValueError("nonempty site row of mass 1/k per site required")
    i = next(i for i, w in enumerate(row) if w)
    rotated = row[i:]+row[:i]
    result = []
    for bit in (0, 1):
        c, _ = scan(rotated, k, bit)
        if (c > 0) == bit:
            d, z = scan(rotated, k, c)
            assert c == d
            result.append(z[-i:]+z[:-i])
    return tuple(result)


def inverse(y, k):
    """One finite inverse on k-Dyck positions."""
    row = [0]*(k*(len(y)-1)+2)
    for i in y:
        row[i] += 1
    _, z = scan(row, k)
    return tuple(i for i, w in enumerate(z[1:]) for _ in range(w))
