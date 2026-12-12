"""Variable exchange at two simultaneous balanced cuts."""

from dataclasses import dataclass

from controlled_peak import positions
from snaperz import sweep


@dataclass(frozen=True)
class Packet:
    """An initial wait, a consecutive erasure run, and the remaining prefix."""

    wait: int
    run: int
    rest: tuple

    def minimum(self, head):
        return self.wait + 2*self.run - 2 + head


@dataclass(frozen=True)
class Jump:
    packet: Packet
    head: int
    endpoint: tuple | None
    terminal: int | None

    @property
    def minimum(self):
        return self.packet.minimum(self.head)


def first_packet(prefix):
    """Stop just after the first complete erasure run from a nonsilent prefix."""
    x = start = tuple(prefix)
    positions(start)
    wait = 0
    while True:
        wait += 1
        x = sweep(x)
        if x[-1]:
            break
        if x == start:
            raise ValueError("the supplied prefix is silent")
    r, x = 1, x[:-1]
    while x:
        y = sweep(x)
        if not y[-1]:
            break
        x = y[:-1]
        r += 1
    return Packet(wait, r, x)


def transfer(packet, suffix):
    """Exact minimum time criterion, with positive-time terminal visits."""
    z = tuple(suffix)
    positions(z)
    visits = 0
    for _ in range(packet.wait-1):
        z = sweep(z)
        visits += z[-1]
    a, z = z[0], z[1:]
    w, r = packet.rest, packet.run
    if w:
        for _ in range(a+r-1):
            w = sweep(w)
            if w[-1]:
                return Jump(packet, a, None, None)
    if z:
        for _ in range(2*r-1):
            z = sweep(z)
            visits += z[-1]
    y = (0,) + z
    for _ in range(a):
        y = sweep((y[0]+1,) + y[1:])
        visits += y[-1]
    return Jump(packet, a, w + (1,)*r + y, visits)


def exchange(prefix, suffix):
    return transfer(first_packet(prefix), suffix)


@dataclass(frozen=True)
class Guard:
    wait: int
    run: int
    capacity: int | None

    def accepts(self, head):
        return self.capacity is None or head <= self.capacity


def ones_guard(m):
    """First-packet data and the exact head capacity at an all-one prefix."""
    if type(m) is not int or m < 1:
        raise ValueError("positive width required")
    if m == 16:
        return Guard(436, 16, None)
    if not m % 16:
        if m % 32:
            return Guard(436, 8, 1)
        return Guard(436, 8, {32: 1421, 64: 366325}.get(m, 4413))
    r = ((1 if m % 4 == 1 else 3) if m % 2 else m & -m)
    waits = {1: 1, 2: 2, 3: 1, 4: 6, 8: 16, 16: 436}
    wait = waits[r]
    if m == r:
        return Guard(wait, r, None)
    p = m-r
    other = waits[min(16, p & -p)]
    return Guard(wait, r, other-wait-2*r+1)
