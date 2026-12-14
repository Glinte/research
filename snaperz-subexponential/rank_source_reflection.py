"""Reconstruct the partner's opening key from a source's closing context."""


def partner_opening(closing, radius):
    """Return R letters of (left pile, right support) in inverse time.

    The input starts just *after* a maximal 01 run, also in inverse time.
    R+n letters always suffice for a packed orbit of width n.
    """
    if radius < 0:
        raise ValueError("nonnegative radius required")
    piles = [0] * radius
    supports = []
    for left, right in closing:
        offset = len(supports)
        if offset >= radius:
            break
        # A pile maps to one contribution at each of its reflected ticks.
        for j in range(offset, min(offset + left, radius)):
            piles[j] += 1
        if not left:
            supports.append(right)
        elif not right:
            supports.append(0)
            supports.extend([1] * min(left - 1, radius - offset - 1))
    if len(supports) != radius:
        raise ValueError("closing context too short")
    return tuple(zip(reversed(piles), reversed(supports), strict=True))
