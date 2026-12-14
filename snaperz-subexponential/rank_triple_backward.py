"""Backward strip replay with an adjusted boundary mass and mixed comparisons."""

from snaperz import sweep


def undo(after, support, hit, adjustment, change):
    """Undo one inverse tick. adjustment is the new right adjustment.

    The right reading is P_r+Y_r with Y_r=0 when r is empty. change is
    its forward difference on this inverse tick. Return old piles, old
    adjustment and the physical right flux.
    """
    row = list(after)
    row[0] = row[0] + hit if support else 0
    row = list(sweep(row))
    z = row[-1]
    if z == 0:
        flux = 0
    elif z == 1:
        flux = adjustment - change
    else:
        flux = -1
    row[-1] += flux
    return tuple(row), adjustment - change - flux, flux


def replay(final, adjustment, masks, changes, waiting):
    """Return all strip rows and right adjustments in chronological order.

    masks contains triples (M_{l-2}, M_{l-1}, M_l) with a two-tick prefix.
    waiting means the last tick of the changes is occupied at l without a
    collision. The terminal row is one tick later.
    """
    if len(masks) != len(changes) + 2:
        raise ValueError("need a two-tick mask prefix")
    rows = [(tuple(final), adjustment)]
    for t in range(len(changes) - 1, -1, -1):
        a, _, c = masks[t]
        other_a, _, other_c = masks[t + 1]
        _, left, hit = masks[t + 2]
        if hit:
            support = True
            waiting = not other_c and not c and not (a and not other_a)
        else:
            waiting = waiting and not left
            support = waiting
        final, adjustment, _ = undo(final, support, hit, adjustment, changes[t])
        rows.append((final, adjustment))
    rows.reverse()
    return rows


def groups(h, m, u):
    """The two independent triples of left masks in the one-distance test."""
    if m < 32 or h < 2 * m or not m // 4 <= u < m // 2:
        raise ValueError("require m>=32, h>=2m and a shift in the chosen range")
    d = m // 4
    return tuple(tuple(l - v for v in (2, 1, 0)) for l in (h - u, h - u - d))
