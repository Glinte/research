"""Transport the signed triple reading one cut to the right in inverse time."""

from itertools import accumulate, pairwise, product

from rank_birth_tail import replay_clock


def encode(left, right):
    """The state forgets right support at G=1."""
    g = max(0, left - 1) + bool(right)
    return g if g < 2 or right else -g


def step(state, v, triple):
    """Given V_i and T_{i+1}, return the new state and V_{i+1}."""
    if state == -1 or v > 1 or triple not in (0, 1):
        raise ValueError("invalid state or letter")
    if state < 0:
        if v or triple:
            raise ValueError("empty right site")
        return 1, state + 1
    if state == 0:
        if v > 0 or triple:
            raise ValueError("zero gap")
        return encode(1 - v, 0), 0
    if v < 0:
        if state > 1 or triple:
            raise ValueError("inconsistent birth")
        return 1 - v, 0
    new = state + triple - v
    if new > 1 and not triple:
        new = -new
    return new, int(triple)


def crossing(piles, i):
    """Read V_i directly from a physical row."""
    if piles[i]:
        return int(i + 1 < len(piles) and all(piles[i - 1 : i + 2]))
    return -max(0, piles[i - 1] - 2)


def advance(candidates, old, new):
    g = [b - a for a, b in pairwise(old)]
    v = [b - a for a, b in zip(old, new, strict=True)]
    result = set()
    for s in candidates:
        if not s[-1] and v[-1] > 0:
            continue
        if any(g[j] < s[j + 1] or (not s[j] and g[j] != s[j + 1]) for j in range(3)):
            continue
        if any((v[j] == 1) != all(s[j - 1 : j + 2]) for j in (1, 2)):
            continue
        tail = tuple(v[j + 1] + (1 - s[j] if s[j + 1] else g[j]) for j in range(3))
        if set(tail) <= {0, 1}:
            result.update((bit, *tail) for bit in (0, 1))
    assert len({s[-1] for s in result}) == 1
    return result


def native(bit, old, new):
    g = old[-1] - old[-2]
    missing = g == 1 and old[-2] % 2 == 0 and new[-2] - old[-2] != 1
    return new[-1] - old[-1] + (int(missing) if bit else g)


def replay_strip(n, before, piles, right_support, previous, direct, reflected):
    """Emit the initial strip and each subsequent row with its left prefix mass.

    Start at s with mass before anchor a and piles on [a,r). The returned
    strip begins at l=a+3, or l=a+1 for two cuts on even packed laps.
    Each direct row gives T_a through T_l followed by T_r (zero at r=n).
    previous is T_a(s-1). The reflected stream reads T_a(-2-s-u) for
    u=0,...,k+n-1. No exterior pile sizes enter after initialization.
    """
    k = len(direct)
    if not k:
        raise ValueError("need a positive number of transitions")
    width = len(direct[0]) - 1
    if width not in (2, 4) or (width == 2 and n % 2):
        raise ValueError("use four cuts or two on an even packed lap")
    if len(piles) < width or any(len(row) != width + 1 for row in direct):
        raise ValueError("inconsistent piles or observation width")
    state = [encode(piles[j], piles[j + 1]) for j in range(width - 1)]
    prefix = list(accumulate(piles[: width - 1], initial=before))
    old = tuple(prefix[j] + bool(piles[j]) for j in range(width))
    w = [previous] + [row[0] for row in direct]
    q = replay_clock(n, old[0] - previous, w[:-1], reflected)
    x = tuple(piles[width - 1 :])
    mass = prefix[-1]
    bit = int(bool(x[0]))
    if width == 4:
        known = int(bool(piles[2])), bit
        candidates = {(*head, *known) for head in product((0, 1), repeat=2)}
    yield mass, x
    for t, obs in enumerate(direct):
        changes = [q[t + 1] + w[t + 1] - old[0]]
        for j in range(width - 1):
            state[j], out = step(state[j], changes[-1], obs[j + 1])
            changes.append(out)
        new = tuple(a + b for a, b in zip(old, changes, strict=True))
        if width == 4:
            candidates = advance(candidates, old, new)
            bit = next(iter(candidates))[-1]
        else:
            bit = native(bit, old, new)
        after = new[-1] - bit
        flux = [mass - after] + [
            left * (not right) - bool(left)
            for left, right in zip(x, (*x[1:], right_support), strict=True)
        ]
        if right_support:
            right_support = int(not x[-1] or obs[-1])
        else:
            right_support = int(x[-1] > 1)
        x = tuple(pile + flux[j] - flux[j + 1] for j, pile in enumerate(x))
        old, mass = new, after
        assert bool(x[0]) == bit
        yield mass, x
