"""Cross a lower terminal interval using only the isolated suffix.

The lower endpoints are stored as Y and F X for the arc X -> Y.
No replay of that input arc is included. See cut-time-transmission.md.
"""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from cut_time_peaks import power
from reflection_bridge import contact_reflection_diagonal as reflect
from snaperz import sweep


@dataclass(frozen=True)
class Arc:
    """A promised lower arc with gap measured in ordinary sweeps."""

    y: tuple
    fx: tuple
    gap: int

    def __post_init__(self):
        if (len(self.y) != len(self.fx) or not self.y or
                self.y[-1] != 1 or self.fx[-1] != 1 or
                type(self.gap) is not int or self.gap <= 0):
            raise ValueError("two terminal words and a positive gap required")


@dataclass(frozen=True)
class Transmission:
    """Readout from the new terminal endpoint in the inverse direction.

    An early readout gives the gap alone. Otherwise 'before' is the
    reflection of the physical word 'distance' sweeps back, and 'arc'
    supplies the exact result if its following sweep is terminal.
    """

    distance: int
    early: bool
    before: tuple = ()
    arc: Arc = None


def transmit(lower, u):
    """Test one nonempty Catalan suffix. Stop upon an internal terminal.

    Charge at most one period of u or the tested horizon, whichever
    comes first, plus a quadratic-cost suffix reflection.
    """
    if not u:
        raise ValueError("nonempty suffix required")
    rhs = sweep((1,) + u)
    if not rhs[-1]:
        raise ValueError("suffix does not give a new terminal endpoint")
    d = lower.gap + len(u) - 2
    z = u
    j = 0
    while True:
        if z[-1]:
            return Transmission(j + 1, True)
        if j == d:
            break
        z = inverse_sweep(z)
        j += 1
        if z == u:
            z = power(u, -(d % j))
            break
    v = reflect(z)
    before = inverse_sweep(lower.fx) + v
    out = sweep((1,) + v)
    arc = None
    if out[-1]:
        arc = Arc(lower.y[:-1] + rhs, lower.fx[:-1] + out, d + 2)
    return Transmission(d + 1, False, before, arc)


SHORT = (1, 1, 3, 1, 0, 0)
LONG = (3, 1, 0, 0, 1, 1, 1, 1, 3, 1, 0, 0)


def native_extension(lower, u):
    """Apply one of the two constant-width modular rules."""
    if lower.gap % 2 or lower.y[-2:] != (1, 1) or lower.fx[-2:] != (1, 1):
        raise ValueError("expected an aligned native arc")
    h = lower.gap // 2
    if not ((u == SHORT and h % 3 == 0) or (u == LONG and h % 21 == 15)):
        raise ValueError("unsupported suffix or lower gap residue")
    ending = power((1, 1) + u, 2)
    return Arc(lower.y[:-2] + ending, lower.fx[:-2] + ending,
               lower.gap + len(u))


def encode(lower, bits):
    """Insert 42 cells per input bit while preserving the gap residue."""
    if lower.gap % 42 != 30:
        raise ValueError("an ordinary gap congruent to 30 modulo 42 required")
    code0 = (SHORT,) * 7
    code1 = (LONG,) + (SHORT,) * 5
    ending = []
    for bit in bits:
        if bit not in (0, 1):
            raise ValueError("binary choices required")
        for u in code1 if bit else code0:
            ending.extend(power((1, 1) + u, 2)[:-2])
    if lower.y[-2:] != (1, 1) or lower.fx[-2:] != (1, 1):
        raise ValueError("expected native endpoints")
    word = tuple(ending) + (1, 1)
    return Arc(lower.y[:-2] + word, lower.fx[:-2] + word,
               lower.gap + len(ending))
