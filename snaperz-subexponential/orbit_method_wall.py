"""Contract low-mass wall addresses without traversing the intervening runs."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import retiming_word_fast
from snaperz import sweep


def _address(i):
    name = tuple(i)
    if any(type(a) is not int or a < 0 for a in name):
        raise ValueError("expected nonnegative integer address digits")
    return name


def mass(i):
    return 1 + len(i) + sum(i)


def _pack(i):
    z = ()
    for a in reversed(i):
        z = (a,) + inverse_sweep(z)
    return z


def _unpack(z):
    digits = []
    while z:
        digits.append(z[0])
        z = sweep(z[1:])
    return tuple(digits)


def pair(i):
    """The mass-preserving matching L in excess coordinates."""
    z = _pack(_address(i))
    return _unpack(sweep(retiming_word_fast(z)))


def tail_digits(z):
    """Normalize an arbitrary physical tail beyond the active site."""
    return _unpack(retiming_word_fast(_address(z)))


def physical_tail(t):
    return retiming_word_fast(_pack(_address(t)))


def internal(i):
    """Positive-side action at cut one, including the leading slack."""
    name = _address(i)
    if len(name) < 2:
        return name
    return (name[1], name[0]) + pair(name[2:])


@dataclass(frozen=True)
class Crossing:
    target: tuple[int, ...]
    duration: int
    visits: int
    runs: int
    gates: int
    terminal: int


def cross(i, tail=()):
    """Use normalized tail digits. Count post-sweep positive sites and entries."""
    name = _address(i)
    digits = _address(tail)
    k = len(name)+1
    rest = physical_tail(digits)
    z = (0,) + sweep(rest)
    visits = int(z[-1] > 0)
    runs = int(bool(rest) and rest[-1] == 0 and z[-1] > 0)
    gates = max(0, len(rest)-1)

    def inject(count):
        nonlocal z, visits, runs, gates
        # After length(z) injections all sites are positive.
        explicit = min(len(z), count)
        for _ in range(explicit):
            positive = z[-1] > 0
            z = sweep((z[0] + 1,) + z[1:])
            gates += len(z)-1
            visits += z[-1] > 0
            runs += not positive and z[-1] > 0
        if count > explicit:
            extra = count - explicit
            z = z[:-1] + (z[-1]+extra,)
            visits += extra

    # The first drop from the run end leaves terminal zero.
    for a in reversed(name):
        inject(a)
        positive = z[-1] > 0
        z = (0,) + sweep(z)
        gates += len(z)-2
        visits += z[-1] > 0
        runs += not positive and z[-1] > 0
    inject(k)
    if min(z[:k]) == 0:
        raise AssertionError("the new entry must be positive through the cut")
    target = tuple(a-1 for a in z[:k-1])
    if digits:
        # The new suffix is injection into (0,E(t')).
        if z[k] or z[k-1] < 1:
            raise AssertionError("expected an injection at the cut")
        target += (z[k-1]-1,) + _unpack(z[k+1:])
    elif z[-1] != 1:
        raise AssertionError("terminal singleton expected")
    return Crossing(target, mass(name)+k, visits, runs, gates, z[-1])


def induced(m, i):
    """First reflected entry among all names of mass at most floor((M+k-1)/2)."""
    name = _address(i)
    if type(m) is not int or 2*mass(name) >= m + len(name) + 1:
        raise ValueError("address above the guaranteed first-return range")
    return cross(name)
