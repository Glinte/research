"""Finite two-phase windows for the no-reset alternative in height-rows.md."""

from orbit_lift_returns import components


def _word(values, gap):
    return bytes(values) if gap < 255 else tuple(values)


def saturated(gap):
    """Odd-level words beginning and ending at 1, all positives falling."""
    if type(gap) is not int or gap < 2 or gap % 2:
        raise ValueError("positive even gap required")
    for mask in range(1 << (gap//2-1)):
        a = [1]
        for j in range(1, gap//2+1):
            if j == gap//2 or mask >> (j-1) & 1:
                a.append(0)
                a.extend(range(2*j+1-len(a), 0, -1))
        yield _word(a, gap)


def transfer(a, bit):
    """Two forward height lifts with initial values bit,1."""
    b, c = bit, 1
    result = [c]
    for x, y in zip(a, a[1:]):
        z = min(b, x) if y < x else x+1-(b == x+1)
        c = min(c, b) if z < b else b+1-(c == b+1)
        result.append(c)
        b = z
    if b <= 1 and c == 1:
        return _word(result, len(a)-1)
    return None


def graph(gap):
    """All endpoint-compatible profiles reachable from a saturation."""
    roots = set(saturated(gap))
    pending = list(roots)
    result = {}
    while pending:
        a = pending.pop()
        if a in result:
            continue
        row = []
        for bit in (0, 1):
            c = transfer(a, bit)
            if c is not None:
                row.append((c, bit))
                if c not in result:
                    pending.append(c)
        result[a] = row
    return roots, result


def viable(gap):
    """Saturated vertices admitting returns through both initial bits."""
    roots, edges = graph(gap)
    return {tuple(a) for component in components(edges)
            for a in roots & component
            if sum(c in component for c, _ in edges[a]) == 2}


if __name__ == "__main__":
    for gap in range(2, 29, 2):
        print(gap, sorted(viable(gap)))
