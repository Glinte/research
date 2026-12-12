"""Restart the alternating layer counter at a known ordinary phase."""

from dataclasses import dataclass

from controlled_peak import positions
from facilitated_sweep import layers, offsets
from parity_layers import flips, pack
from snaperz import sweep


def retime(x):
    """Retimed gaps with the final gate in the first layer."""
    n = len(x)
    if not n:
        raise ValueError("nonempty Catalan word required")
    u, v = layers(n)
    delays = offsets(n, tuple(u)+tuple(v))
    sites = [0]*n+[n]
    for t in range(max(delays)+1):
        if t:
            x = sweep(x)
        for i, site in enumerate(positions(x)):
            if delays[i] == t:
                sites[i] = site
    return tuple(b-a for a, b in zip(sites, sites[1:]))


@dataclass(frozen=True)
class Idle:
    multiple: int
    scanned: int
    last: int
    first_tail_hit: int | None

    def unique(self):
        """Sufficient arithmetic test, without factoring the multiple."""
        return all(self.multiple % k for k in range(2, self.multiple//self.scanned+1))

    def result(self, n):
        if not self.unique():
            raise ValueError("primitivity not certified by the final interval")
        p = self.multiple
        epsilon = self.last if p % 2 == 0 else 0
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)


def resume(x, phase, tail=1, limit=None):
    """Promised x=A^phase R_n. Scan to the next idle layer.

    Also locate the first hit of the last 'tail' occupancy cells at ordinary
    times phase+1, ..., floor(multiple/2), including the even midpoint.
    """
    n = len(x)
    if type(phase) is not int or phase < 0 or type(tail) is not int or not 1 <= tail <= n:
        raise ValueError("nonnegative phase and tail length in 1..n required")
    if limit is not None and (type(limit) is not int or limit < 0):
        raise ValueError("nonnegative layer cap required")
    word = pack(retime(x))
    mask = (1 << (2*n-1))-1
    region = ((1 << tail)-1) << (2*n-1-tail)
    first = None
    depth = 2*phase
    while limit is None or depth-2*phase < limit:
        depth += 1
        moves = flips(word, (n-depth) % 2, mask)
        word ^= moves
        if depth % 2 == 0 and first is None and (word ^ (word << 1)) & region:
            first = depth//2
        if not moves:
            last = (word ^ (word << 1)) >> (2*n-2) & 1
            return Idle(depth, depth-2*phase, last, first)
    return None
