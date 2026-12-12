"""Vary the even mass at successive active pulls through a fixed physical cut."""

from peak_gap_code import decode
from snaperz import sweep
from wall_even import Even

SEED = (0,)*15
EXCLUDED = frozenset(
    SEED+(217, 0, v, 0, 0, 0, 1, 0, 0, 0, w)
    for v in (1, 3) for w in range(7)
)
TARGET = min(EXCLUDED)
# At each pull the total through site 27 is 28 + twice the next digit.
BRIDGE = "020101122222222222222222200010101010112222222222211221220"


def prefix(name):
    """Occupancies before the positive site, from a half-unit address."""
    code = [1]
    for v in name:
        code.extend([0]*(2*v))
        code.append(1)
    return decode(code)


def advance(wall, name, r):
    """Next pull and elapsed sweeps when the chosen mass is 2r."""
    if r < wall.label(name).cost:
        raise ValueError("insufficient mass")
    z, d = wall.outside(r, name)
    row = wall.label(z)
    return row.mate, 2*(d+row.length(r))


def physical(u, r):
    """Check a transition without using names or either matching."""
    a = 2*r-sum(u)
    if a <= 0 or sweep(u)[-1] != 1:
        raise ValueError("expected a positive pull")
    y = sweep(u+(a,))
    t = 1
    while True:
        z = sweep(y)
        if y[-1] and not z[-1]:
            return y[:-1], t
        y = z
        t += 1


def closure(start, limit, first, move):
    """Directed reachability over the permitted half masses at each vertex."""
    seen = {start}
    todo = [start]
    while todo:
        x = todo.pop()
        for r in range(first(x), limit+1):
            y, _ = move(x, r)
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen


def reached(wall, start, limit):
    return closure(start, limit, lambda x: wall.label(x).cost,
                   lambda x, r: advance(wall, x, r))


def names(wall, h, m, x=SEED):
    """All extensions of the kernel address present at half mass m."""
    label = wall.label(x)
    if label.cost > m:
        return
    if len(x) == h-1:
        yield x
    else:
        for v in range(label.length(m)):
            yield from names(wall, h, m, x+(v,))


def survey(h):
    """All minimum-mass names and the exceptions with one extra pair available."""
    if type(h) is not int or h < 16:
        raise ValueError("expected a cut at or above sixteen")
    wall = Even()
    m = (h+2)//2
    seen = reached(wall, (0,)*(h-1), m+1)
    targets = set(names(wall, h, m))
    result = len(targets), len(seen), targets-seen
    wall.label.cache_clear()
    wall.inside.cache_clear()
    return result


def check():
    """Validate all the finite counts in the one-pair table."""
    for h in range(16, 28):
        size, total, missing = survey(h)
        expected = EXCLUDED if h == 27 else frozenset()
        if missing != expected:
            raise AssertionError((h, len(missing)))
        print(h, size, total, len(missing))


if __name__ == "__main__":
    check()
