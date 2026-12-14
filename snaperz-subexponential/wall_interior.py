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


def delay_terms(wall, mass, name):
    """Generate the shorter (mass, address) terms for a nonempty address.

    All summands are nonnegative. For the empty address use the mass itself.
    """
    x, u = name[:-1], name[-1]
    if u:
        if mass-u >= wall.birth(x)[0]:
            yield mass-u, x
        return
    while True:
        yield mass, x
        y, _ = wall.outside(mass, x)
        b, g = wall.birth(y)
        if b < mass:
            if not g:
                yield b, wall.turn(y)
            return
        x = wall.turn(y)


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
