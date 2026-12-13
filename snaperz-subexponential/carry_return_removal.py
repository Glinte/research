"""Binary-mass encoding of the unit-removal form in carry-return-removal.md."""

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import injection_power, retiming_word_fast
from carry_return_openings import scan
from carry_return_turn import undo
from frontier_retention import triangle, untriangle
from snaperz import sweep


def retime(row):
    """S on arbitrary nonnegative words."""
    y = ()
    for a in reversed(row):
        y = inverse_sweep(injection_power((0,)+y, a))
    return y


def restore(row):
    """S inverse via particle reflection and gate retiming."""
    y = inverse_sweep(retiming_word_fast(row))
    out = []
    while y:
        out.append(y[0])
        y = inverse_sweep(y[1:])
    return tuple(out)


def delta(row):
    """Count removals and strip the first zero without looping over the mass."""
    y = retime(row)
    return y[:1]+restore(sweep(y[1:]))


def encode(row):
    """W, the full sequence of removal counts."""
    return untriangle(retime(row))


def decode(word):
    return restore(triangle(word))


def collision(a, b):
    """Frontier collision via exactly two intervening B scans."""
    return encode(scan(scan((a,)+decode(b))))


def conjugacy(row):
    """M leaves the head unchanged."""
    return row[:1]+retime(row[1:])


def step(row, d, q):
    """Conjugate arithmetic-family step. Both sweep powers are literal."""
    if not row or d < 0 or q < 0:
        raise ValueError("need a nonempty word and nonnegative parameters")
    head = row[0]
    for _ in range(q+1):
        row = scan(row)
    y = delta(row)
    z = y[1:]
    if not d:
        z = undo(z)
    for _ in range(d-1):
        z = scan(z)
    return y[:1]+z, head+d+q
