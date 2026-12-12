"""Finite two-stream scattering for the involutive Snaperz gap gate.

Streams are increasing tuples of nonnegative pulse addresses, starting at
zero. A row is sparse even when a gap in either input has many binary digits.
"""

from collections import Counter
from dataclasses import dataclass


def _pulses(stream):
    stream = tuple(stream)
    if any(type(x) is not int or x < 0 for x in stream):
        raise ValueError("expected nonnegative integer pulse addresses")
    if any(b <= a for a, b in zip(stream, stream[1:])):
        raise ValueError("expected strictly increasing pulse addresses")
    return stream


def row(incoming, columns):
    """Return one horizontal exit bit and sorted (address, mass) columns."""
    a = incoming
    vertical = []
    pos = 0
    for j, b in columns:
        if pos < j and a >= 2:
            vertical.append((pos, a))
            a = 0
        if a == 0:
            vertical.append((j, 1))
            a = b - 1
        elif a == 1:
            a = b + 1
        else:
            vertical.append((j, a))
            a = b
        pos = j + 1
    if a >= 2:
        vertical.append((pos, a))
        a = 0
    return a, tuple(vertical)


@dataclass(frozen=True)
class Scattering:
    right: tuple[int, ...]
    bottom: tuple[int, ...]
    rows: int


def scatter(left, top):
    """Free evolution with all missing inputs zero.

    Input and output pulses are specified by addresses. Each incoming and
    outgoing stream is binary. The rows field charges all evaluated rows,
    including the final quiet rows, but excludes skipped stretches of zeros.
    """
    left, top = _pulses(left), _pulses(top)
    columns = tuple((j, 1) for j in top)
    right = []
    t = rows = 0
    for incoming in (*left, None):
        while (incoming is None or t < incoming) and any(b > 1 for _, b in columns):
            out, columns = row(0, columns)
            if out:
                right.append(t)
            rows += 1
            t += 1
        if incoming is not None:
            out, columns = row(1, columns)
            if out:
                right.append(incoming)
            rows += 1
            t = incoming + 1
    bottom = tuple(j for j, _ in columns)
    return Scattering(tuple(right), bottom, rows)


def inverse_scatter(right, bottom):
    """Undo an actual pair of outputs by reversing time in the rectangle.

    An arbitrary nonnegative pair need not come from nonnegative inputs.
    """
    right, bottom = _pulses(right), _pulses(bottom)
    h = max(right, default=-1)
    w = max(bottom, default=-1)
    back = scatter((w - j for j in reversed(bottom)),
                   (h - i for i in reversed(right)))
    left = _pulses(h - i for i in reversed(back.bottom))
    top = _pulses(w - j for j in reversed(back.right))
    return left, top


def gap_packet(state):
    """Vertical column masses (1, gaps(state)) for a Catalan input."""
    n = len(state)
    if any(type(v) is not int or v < 0 for v in state) or sum(state) != n:
        raise ValueError("expected a Catalan state")
    columns = Counter({0: 1})
    mass = 0
    for i, v in enumerate(state):
        mass += v
        if mass <= i:
            raise ValueError("expected a Catalan state")
        columns[mass] += 1
    return tuple(columns.items())


def driven_packet(state, steps):
    """Use a dense left input. Exit positions equal zero-based erasure times."""
    if type(steps) is not int or steps < 0:
        raise ValueError("expected a nonnegative step count")
    columns = gap_packet(state)
    right = []
    for t in range(steps):
        out, columns = row(1, columns)
        if out:
            right.append(t)
    return tuple(right), columns


def _composition(parts):
    parts = tuple(parts)
    if not parts or any(type(v) is not int or v < 1 for v in parts):
        raise ValueError("expected a nonempty positive composition")
    return parts


def top_input(parts):
    """Supply column zero and one column at every positive prefix sum."""
    total = 0
    addresses = [0]
    for v in _composition(parts):
        total += v
        addresses.append(total)
    return tuple(addresses)


def _marker(remaining):
    # The first column mass is a carrier, which starts a gap scan.
    a = 0
    if remaining[0][0] == 0:
        a = remaining[0][1]
        remaining = remaining[1:]
    return row(a, tuple((j - 1, b) for j, b in remaining))


def marker_bits(parts):
    """One-based times when a stopped marker drops on a positive composition."""
    remaining = tuple((j - 1, 1) for j in top_input(parts)[1:])
    t = 0
    pulses = []
    while remaining:
        out, remaining = _marker(remaining)
        t += 1
        if out:
            pulses.append(t)
    return tuple(pulses)


def dual(parts):
    """Stopped-time involution on positive compositions starting with one."""
    parts = _composition(parts)
    if parts[0] != 1:
        raise ValueError("the dual requires a first part equal to one")
    times = marker_bits(parts)
    return (1,) + tuple(b - a for a, b in reversed(list(zip(times, times[1:]))))


def absorbed(parts, m):
    """Whether all top pulses after the first have left to the right."""
    if type(m) is not int or m < 1:
        raise ValueError("expected a positive horizontal run length")
    return scatter(range(m), top_input(parts)).bottom == tuple(range(m, 2 * m))
