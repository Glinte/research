"""Finite two-phase windows for the no-reset alternative in height-rows.md."""

from itertools import product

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


def predecessors(y, parity):
    """Previous rows with the last site discarded, retaining necessary tests."""
    for carry in (0, 1, 2):
        x = []
        for i in reversed(range(len(y)-1)):
            w = 1+y[i]-y[i+1]
            carry = 0 if carry == 1 else w+(carry > 1)
            a = 1+y[i]-carry
            if a < 0 or (i % 2 and a % 2 != parity) or (i == 0 and a > 1):
                break
            x.append(a)
        else:
            yield tuple(reversed(x))


def earlier_bits(z, steps=13):
    """Possible marker bits four phases before the paired profile P(z)."""
    if not 4 <= steps < 2*len(z):
        raise ValueError("need four steps and enough sites")
    rows = {(tuple(a for v in z for a in (v, 2*v)), None)}
    for t in range(1, steps+1):
        rows = {(x, x[0] if t == 4 else bit) for y, bit in rows
                for x in predecessors(y, t % 2)}
        if not rows:
            break
    return {bit for _, bit in rows}


def ambiguous(width=11, steps=13):
    """Paired prefixes surviving the backward test in both orientations."""
    for tail in product((0, 1), repeat=width-1):
        z = (0,)+tail
        a = earlier_bits(z, steps)
        if a:
            b = earlier_bits(tuple(1-v for v in z), steps)
            if b:
                yield z, a, b


if __name__ == "__main__":
    for gap in range(2, 29, 2):
        print(gap, sorted(viable(gap)))
    for z, a, b in ambiguous():
        print("".join(map(str, z)), a, b)
