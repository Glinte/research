"""First loss of an ordinary even projection under an arbitrary Catalan tail."""

from dataclasses import dataclass

from controlled_peak import positions
from defect_front import front
from mass_prefix import project
from snaperz import sweep


@dataclass(frozen=True)
class Exit:
    # First *disagreeing* time, counting output states, or None for infinity.
    clock: int | None
    joint_steps: int
    lower_steps: int
    cut: int | None
    contact: int | None


def first_exit(state, mass):
    """Use one smaller first-passage search and at most 2*mass full sweeps.

    When the fixed cut is active, contact is the absolute time at which
    the left orbit first reaches cut-1. lower_steps includes the subsequent
    descent and first rising step. An infinite response needs a closed lap.
    """
    state = tuple(state)
    particles = positions(state)
    if type(mass) is not int or not 1 <= mass < len(state):
        raise ValueError("the retained mass must define a proper cut")
    u = project(state, mass)
    if front(u) is not None:
        raise ValueError("the retained state must be in an even sector")
    t = 0
    while particles[mass] - particles[mass-1] < 2:
        y = sweep(state)
        t += 1
        # The lower state's last particle must move. A stall occurs
        # exactly on a stopped rise, the first disagreement.
        new = positions(y)
        if new[mass-1] == particles[mass-1]:
            return Exit(t, t, 0, None, None)
        state, particles = y, new

    j = particles[mass]
    u = project(state, mass)
    y = u
    h = 0
    while True:
        y = sweep(y)
        h += 1
        if y[j-1]:
            break
        if y == u:
            return Exit(None, t, h, j, None)
    contact = t + h
    r = j-1
    while True:
        y = sweep(y)
        h += 1
        if r+1 < mass and y[r+1]:
            return Exit(t+h, t, h, j, contact)
        r -= 1
