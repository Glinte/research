"""Halve a divider by aligning odd ranks with their incoming pulse blocks."""

from dataclasses import dataclass

from divider_order import lap as end_lap
from frontier_divider import Lap


@dataclass(frozen=True)
class Pairing:
    digits: tuple
    labels: tuple
    phase: int
    radix: int = 4

    def state(self):
        return expand(self.digits, self.labels, self.phase, self.radix)

    def lift(self, p, m):
        """Lift a period and its final trigger count."""
        q = self.radix
        if not self.labels:
            return p, m
        if len(self.labels) == len(self.digits):
            return q*p, q*m
        return q*p, (m+q*(p-m) if self.labels[-1] == q-1 else m)


def _check(q, digits):
    if (type(q) is not int or q < 2 or
            any(type(x) is not int or not 0 <= x < q for x in digits)):
        raise ValueError("invalid radix or digits")


def compress(z, q=4):
    """Recognize the paired domain. An unaligned internal digit gives None."""
    z = tuple(z)
    _check(q, z)
    if not z:
        return Pairing((), (), 0, q)
    phase = (q-2-z[0]) % q
    a = phase
    y = []
    labels = []
    # prev[t] holds the last decoded digit at time t.
    prev = []
    for i in range(0, len(z), 2):
        trigger = not i or z[i-1] == q-1
        d = (q-2-z[i]-trigger*(a % q)) % q
        if d == q-1 and i+1 < len(z):
            return None
        labels.append(d)
        if i+1 == len(z):
            break
        a += d
        now = [z[i+1]]*(1+a//q)
        for t in reversed(range(a//q)):
            now[t] = (now[t+1]+(prev[t] == q-1)) % q
        y.append(now[0])
        prev = now
    return Pairing(tuple(y), tuple(labels), phase, q)


def expand(y, labels, phase=0, q=4):
    """Insert odd ranks and retime the old ranks. Canonical phase is in [0,q)."""
    y, labels = tuple(y), tuple(labels)
    _check(q, y+labels+(phase,))
    n = len(y)
    if (not n <= len(labels) <= n+1 or labels and labels[0]
            or q-1 in labels[:n] or not labels and phase):
        raise ValueError("invalid pairing")
    a = phase
    prev = []
    out = []
    for j, d in enumerate(labels):
        trigger = not j or out[-1] == q-1
        out.append((q-2-d-trigger*(a % q)) % q)
        if j == n:
            break
        a += d
        now = [y[j]]
        for t in range(a//q):
            now.append((now[-1]-(prev[t] == q-1)) % q)
        out.append(now[-1])
        prev = now
    return tuple(out)


def strip(z):
    """Return successive lifts from outside in, then the unresolved core."""
    z = tuple(z)
    chain = []
    while z:
        pair = compress(z)
        if pair is None:
            break
        chain.append(pair)
        z = pair.digits
    return chain, z


def lap(z):
    chain, core = strip(z)
    data = end_lap(core)
    p, m = data.slots, data.pulses
    for pair in reversed(chain):
        p, m = pair.lift(p, m)
    return Lap(p, m)


def fully_paired(n, q=4):
    """Number of cycles with no unresolved core and their common period."""
    if type(n) is not int or n < 0:
        raise ValueError("nonnegative length required")
    _check(q, ())
    h = n.bit_length()
    extra = max(0, n.bit_count()-1)
    return q**extra * (q-1)**(n-h-extra), q**h


def _core_word(core):
    from divider_order import pulses
    for p, word in pulses(core):
        pass
    return p, word


def jump(z, t):
    """Digit vector after t signed ordinary slots."""
    from frontier_divider import retreat

    chain, core = strip(z)
    phases = []
    for pair in chain:
        t, d = divmod(t+pair.phase, 4)
        phases.append(d)
    if core:
        p = end_lap(core).slots
        for _ in range(t % p):
            core = retreat(core)
    for pair, d in zip(reversed(chain), reversed(phases)):
        core = expand(core, pair.labels, d)
    return core


def physical(z, t):
    """Physical word at signed ordinary sweep t."""
    from frontier_divider import SLOT, state

    slots, offset = divmod(-t, SLOT)
    return state(jump(z, -slots), offset)


def _potential(chain, p, word, t):
    """Antiderivative of the final pulse bit, with arbitrary additive constant."""
    pieces = []
    for pair in chain:
        n = len(pair.digits)
        t, u = divmod(t+pair.phase+sum(pair.labels[:n]), 4)
        extra = None if len(pair.labels) == n else pair.labels[-1]
        pieces.append((u, extra))
    laps, rem = divmod(t, p)
    value = laps*word.bit_count()+(word & ((1 << rem)-1)).bit_count()
    bit = word >> rem & 1
    for u, extra in reversed(pieces):
        t = 4*t+u
        if extra is None:
            value = 4*value+u*bit
        elif extra == 3:
            value = t-3*value-max(0, u-1)*bit
            bit = int(not bit or not u)
        else:
            value += (u > 3-extra)*bit
            bit *= u == 3-extra
    return value, bit


def visits(z, start, stop):
    """Terminal-one visits on the ordinary half-open sweep interval [start, stop)."""
    from frontier_divider import MARKS, SHIFT, SLOT

    chain, core = strip(z)
    p, word = _core_word(core)

    def at(t, mark):
        slot = (t+SHIFT*len(z)+mark-1)//SLOT
        return _potential(chain, p, word, slot)[0]
    return sum(at(stop, mark)-at(start, mark) for mark in MARKS)
