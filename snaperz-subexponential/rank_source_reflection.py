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


def partner_prefix(closing, n, radius):
    """Reconstruct the partner's augmented opening window without a clock.

    Use the no-child prefix letters (mass before restart, tuple of W).
    The input window is centered at the last source tick and uses radius
    S = 2R + 2n. The source must have length above S.
    """
    size = 2 * radius + 2 * n
    if len(closing) != 2 * size + 1:
        raise ValueError("wrong augmented window length")
    base, letters = closing[size]
    mass = base + sum(x for x, _ in letters)
    outside = partner_opening((word[-1] for _, word in closing[size + 1:]), radius)

    def prefix_at(offset, width):
        # Sample only the last 'width' sites of the prefix and its earlier mass.
        before = 0
        piles = [0] * width
        for j in range(1, n + 1):
            total, word = closing[size - offset + j - mass]
            for x, _ in word[:-width]:
                total += x
            if j <= total:
                before += 1
                continue
            for k, (x, _) in enumerate(word[-width:]):
                total += x
                if j <= total:
                    piles[k] += 1
                    break
        return before, tuple(piles)

    result = []
    for d in range(-radius, radius + 1):
        t = size - d
        nearby = closing[t - radius - n:t + radius + n + 1]
        width = min(len(word) for _, word in nearby)
        heads = [prefix_at(u, width) for u in range(d - radius, d + radius + 1)]
        drop = 0
        for k in range(1, width):
            if all(not x[k - 1] and x[k] for _, x in heads):
                drop = k
        before, x = heads[radius]
        right = outside[d][1] if d < 0 else 1
        bits = tuple(int(v > 0) for v in x[drop + 1:]) + (right,)
        result.append((before + sum(x[:drop]), tuple(zip(x[drop:], bits, strict=True))))
    return tuple(result)
