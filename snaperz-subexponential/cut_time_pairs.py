"""Lifetimes of every nontrivial ordinary mass projection of a native source."""

from controlled_peak import positions
from defect_front import front
from mass_prefix import project
from native_projection import Exit, first_exit
from snaperz import sweep


def paired_exit(state, mass):
    """First projected failure, with one first-passage query at most.

    The upper source must belong to one of the two alternating even sectors.
    The isolated lower state may lie in any sector or have odd width.
    """
    state = tuple(state)
    particles = positions(state)
    if type(mass) is not int or not 2 <= mass < len(state):
        raise ValueError("the retained mass must lie between 2 and n-1")
    if front(state) is not None:
        raise ValueError("upper source outside the even sectors")
    k = mass - mass % 2
    t = 0
    while particles[k] - particles[k-1] < 2:
        t += 1
        y = sweep(state)
        if project(y, mass) != sweep(project(state, mass)):
            return Exit(t, t, 0, None, None)
        state, particles = y, positions(y)
    # From here the even and odd projections fail at the same tick.
    query = first_exit(state, k)
    return Exit(None if query.clock is None else t + query.clock,
                t, query.lower_steps, query.cut,
                None if query.contact is None else t + query.contact)
