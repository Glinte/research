"""Physical site support in the cap-six scanner, from its short local orbits."""

from frontier_counter import pad, trim
from frontier_six_register import PORTS, PRICE, REGISTER, orbit
from snaperz import sweep


def support(register, word, *, zeros=False):
    """Relative sites occupied, or empty at least once, in a scan interval."""
    seen = set()

    def observe(row, offset=0):
        if zeros:
            row = (0,)*offset + row
            seen.update(j for j in range(8) if j >= len(row) or not row[j])
        else:
            seen.update(offset+j for j, v in enumerate(row) if v)

    z = register
    for i, count in enumerate(word[::2]):
        if count:
            shifts, _ = orbit(pad(z))
            for row in shifts:
                observe(row, 1)
            z = trim(shifts[PRICE*count % len(shifts)])
        if 2*i+1 == len(word):
            break
        letter = word[2*i+1]
        y = (0,) + pad(z) + (0,)*(letter-1)
        for _ in range(letter):
            observe(y)
            y = sweep((1+y[0],) + y[1:])
        shifts, _ = orbit(y)
        for row in shifts:
            observe(row)
        y = shifts[(PRICE-1) % len(shifts)]
        z = trim(sweep(y[1:]))
    return frozenset(seen)


def supports(*, zeros=False):
    """Reachable site sets for each safe instruction and input."""
    return {(j, i, x): support(z, port.word(x), zeros=zeros)
            for j, port in enumerate(PORTS) for i, z in enumerate(REGISTER)
            for x in (0, 1) if port.safe(i % 2, i//2, x)}
