"""Full/stopped sweeps in ordered-particle and rightmost-peak coordinates.

This is an exact one-step representation, not a long-time accelerator.
Particle i is the position of the i-th unit of mass, with indices starting
at zero. A sweep transmits a velocity in {-1, 0, 1} from left to right.
"""

from mass_prefix import partial_sweep
from snaperz import sweep


def positions(state):
    """Encode a Catalan occupancy vector as ordered particle positions."""
    n = len(state)
    if not n:
        raise ValueError("a nonempty Catalan state is required")
    out = []
    for i, value in enumerate(state):
        if type(value) is not int or value < 0:
            raise ValueError("nonnegative integer occupancies are required")
        out.extend([i] * value)
        if len(out) < i + 1 or len(out) > n:
            raise ValueError("a Catalan state is required")
    if len(out) != n:
        raise ValueError("mass must equal width")
    return tuple(out)


def occupancies(particles):
    """Decode positions 0 <= p_i <= i in nondecreasing order."""
    particles = tuple(particles)
    if not particles:
        raise ValueError("at least one particle is required")
    out, previous = [0] * len(particles), 0
    for i, position in enumerate(particles):
        if type(position) is not int or not previous <= position <= i:
            raise ValueError("ordered Catalan particle positions are required")
        out[position] += 1
        previous = position
    return tuple(out)


def velocity(gap, previous, joined_right):
    """Local carrier rule; (gap=0, previous=+1) is unreachable.

    joined_right means that the next OLD particle is at this position.
    For the final particle it is the external stopped-sweep control.
    """
    if type(gap) is not int or gap < 0 or previous not in (-1, 0, 1):
        raise ValueError("nonnegative gap and a velocity in {-1,0,1} required")
    if type(joined_right) is not bool:
        raise ValueError("joined_right must be Boolean")
    if gap == 0:
        if previous == 1:
            raise ValueError("a pushed particle was last in its old segment")
        return -1 if previous == -1 else int(not joined_right)
    if gap == 1:
        return {-1: 0, 0: -1, 1: int(not joined_right)}[previous]
    if gap == 2 and previous == 1:
        return -1
    return 0


def particle_step(particles, stopped=False):
    """Apply one sweep in O(n) arithmetic operations, without occupancy gates.

    The input must be valid Catalan particle positions. Decode once with
    occupancies() when validation of a caller-supplied input is needed.
    """
    if type(stopped) is not bool:
        raise ValueError("stopped must be Boolean")
    if not particles:
        raise ValueError("at least one particle is required")
    out, carrier = [0], 0
    for i in range(1, len(particles)):
        joined = particles[i + 1] == particles[i] if i + 1 < len(particles) else stopped
        carrier = velocity(particles[i] - particles[i - 1], carrier, joined)
        out.append(particles[i] + carrier)
    return tuple(out)


def height(state):
    return len(state) - max(i for i, value in enumerate(state) if value)


def lift(base, fibre):
    """Insert one rightmost peak with fibre 0 <= r <= h(base)."""
    h = height(base)
    if type(fibre) is not int or not 0 <= fibre <= h:
        raise ValueError("fibre must lie in 0..h(base)")
    out = list(base) + [0]
    out[len(base) - h if fibre == h else len(base) - fibre] += 1
    return tuple(out)


def delete(state):
    """Delete the rightmost peak and retain its integer fibre coordinate."""
    if len(state) < 2:
        raise ValueError("peak deletion requires width at least two")
    out = list(state)
    last = max(i for i, value in enumerate(out) if value)
    out[last] -= 1
    return tuple(out[:-1]), len(state) - 1 - last


def fibre_update(h, fibre, delta, stopped=False):
    """Update r using delta=h(A(base))-h(base), not h(P(base))-h(base)."""
    if type(h) is not int or type(fibre) is not int or not 1 <= h or not 0 <= fibre <= h:
        raise ValueError("positive height and a valid fibre are required")
    if delta not in (-1, 0, 1) or type(stopped) is not bool:
        raise ValueError("a valid height change and Boolean control are required")
    if fibre == h:
        return h + 1 if delta == 1 else (h if stopped else h - 1)
    if delta == 0 and fibre == h - 1:
        return h
    if delta == -1:
        if fibre == h - 2:
            return h - 1
        if fibre == h - 1:
            return h - 1 if stopped else h - 2
    return fibre


def lifted_step(base, fibre, stopped=False):
    """Exact recursive rule. Lower control is stopped iff fibre=h(base)."""
    ordinary = sweep(base)
    h = height(base)
    following = partial_sweep(base) if fibre == h else ordinary
    return following, fibre_update(h, fibre, height(ordinary) - h, stopped)


def run_controls(particles, controls):
    """Compose a supplied control word; charge every represented sweep.

    Return endpoint, elapsed sweeps and pre-sweep terminal-one visit parity.
    Controls are False for full and True for stopped. No return-time search
    or compressed-word constructor is hidden in this operation.
    """
    current, elapsed, parity = tuple(particles), 0, 0
    for stopped in controls:
        parity ^= int(current[-1] == len(current) - 1)
        current = particle_step(current, stopped)
        elapsed += 1
    return current, elapsed, parity
