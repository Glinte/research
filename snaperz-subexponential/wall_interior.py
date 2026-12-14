"""Move through a long inactive gate using just the wall on its right."""

from typing import NamedTuple

from wall_stacks import Count


def length(w):
    """Length of the marker code ending with the last one."""
    return 1+len(w)+sum(w)


def scattering(wall, w):
    """Stopped time on the positive composition (1, w[0]+1, ...)."""
    b, g = wall.birth(w)
    return length(w)+length(wall.turn(w))+g+1-b


def delay(wall, mass, x):
    """Stopped-time gain at run end x relative to its proper prefix."""
    mate, d = wall.outside(mass, x)
    z = wall.turn(mate)
    return d+wall.zeros(mass, z)+length(z)-length(x)


def children(wall, mass, name):
    """Lower pulls in order as (offset, through mass, narrower address)."""
    x, u = name[:-1], name[-1]
    if u:
        if mass-u >= wall.birth(x)[0]:
            yield u+1, mass-u, x
        return
    offset = 1
    while True:
        yield offset, mass, x
        y, d = wall.outside(mass, x)
        offset += d
        b, g = wall.birth(y)
        if b < mass:
            if not g:
                yield offset+mass-b, b, wall.turn(y)
            return
        offset += g
        x = wall.turn(y)


def delay_terms(wall, mass, name):
    """Generate the shorter (mass, address) terms for a nonempty address.

    All summands are nonnegative. For the empty address use the mass itself.
    """
    for _, r, x in children(wall, mass, name):
        yield r, x


def head_blocks(wall, mass, name):
    """Chronological countdown lengths during this run's shifted interval."""
    if not name:
        yield mass
        return
    for r, x in delay_terms(wall, mass, name):
        yield from head_blocks(wall, r, x)


def parent(wall, r, x, mass):
    """Lift a child to a prescribed mass. Return (offset, address) or None."""
    u = mass-r
    if u < 0 or r < wall.birth(x)[0]:
        raise ValueError("the through masses are unavailable")
    if u and wall.zeros(r, x):
        return u+1, x+(u,)

    # Undo the W chain in the zero-digit rule. The extra child at r < mass
    # already lies on an old address, so first take one backwards step.
    current = x
    offset = 1
    while u or wall.birth(current)[0] == mass:
        before, d = wall.outside(mass, wall.turn(current))
        offset += d+wall.zeros(mass, current)
        current = before
        if current == x and r == mass:
            return None
        u = 0
    return offset, current+(0,)


def schedules(wall, mass, name):
    """Through masses from head to wall for each descendant head pull."""
    if not name:
        yield (mass,)
        return
    for r, x in delay_terms(wall, mass, name):
        for prefix in schedules(wall, r, x):
            yield prefix+(mass,)


def locate(wall, schedule):
    """Return (physical offset, last address), or None for a missing lift."""
    if not schedule or schedule[0] < 2:
        raise ValueError("a schedule must begin at mass at least two")
    offset = 0
    name = ()
    for r, mass in zip(schedule, schedule[1:]):
        lift = parent(wall, r, name, mass)
        if lift is None:
            return None
        t, name = lift
        offset += t
    return offset, name


def turn(wall, x, v, w):
    """Return Q and the birth data for x,v,w when the two sides separate."""
    b, g = wall.birth(x)
    r = g-v-scattering(wall, w)
    if v < 0 or r < 0:
        raise ValueError("the two addresses do not fit in the free interval")
    c, f = wall.birth(w)
    return wall.turn(x)+(r,)+wall.turn(w), (b+c-1, f)


class Jump(NamedTuple):
    end: tuple
    counts: Count


def jump(wall, mass, x, v, w):
    """Last decodable run end in the independent interval, including time 0.

    Start at e_(x,v,w). Count sweeps, positive terminal phases and run ends
    strictly after the start through the returned endpoint, including it.
    """
    b, g = wall.birth(x)
    right = mass-b+1
    time = v+length(w)
    if v < 0 or time > g or wall.birth(w)[0] > right:
        raise ValueError("the proposed starting split is unavailable")

    # Keep one representative per right-hand run, or stop at the time limit.
    prefix = []
    current = w
    elapsed = visits = runs = 0
    while True:
        left = time-elapsed-length(current)
        if left >= 0:
            prefix.append((elapsed, visits, runs, current, left))
        y, outside = wall.outside(right, current)
        current = wall.turn(y)
        inside = wall.zeros(right, current)
        elapsed += outside+inside
        visits += 1+inside
        runs += 1
        if elapsed > time or current == w:
            break

    # If we did not reach a full lap then every quotient is zero.
    best = -1
    for t, p, k, z, left in prefix:
        laps, digit = divmod(left, elapsed)
        if t+laps*elapsed > best:
            best = t+laps*elapsed
            result = Jump(x+(digit,)+z,
                          Count(best, p+laps*visits, k+laps*runs))
    return result


def positive_jump(wall, mass, x, v, w):
    """Same jump for a positive suffix, by division and a single rotation."""
    b, g = wall.birth(x)
    a = mass-b-1-sum(w)
    if (v < 0 or v+length(w)+len(w) > g or not all(i > 0 for i in w)
            or a < int(bool(w))):
        raise ValueError("the positive interval is unavailable")
    ring = (a,)+w
    laps, left = divmod(v, sum(ring)+2*len(ring))
    offset = 0
    while left >= ring[-offset]+2:
        left -= ring[-offset]+2
        offset += 1
    rotated = ring[-offset:]+ring[:-offset]
    runs = laps*len(ring)+offset
    elapsed = v-left+rotated[0]-a
    return Jump(x+(left,)+rotated[1:], Count(elapsed, elapsed-runs, runs))
