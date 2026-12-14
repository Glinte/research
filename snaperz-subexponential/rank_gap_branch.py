"""An arbitrary string of 12-rank choices at successive nested contacts."""

from rank_cover import step

BLOCK = (0, 0, 0, 0, 4, 4, 5, 6, 7, 8, 8, 8)
PERIOD = 42


def phase(t):
    x = BLOCK
    for _ in range(t % PERIOD):
        x = step(x)
    return x


def driven(row, gap):
    """Update a block given the distance to the updated predecessor."""
    return step((row[0]-gap,)+row)[1:]


def launch(bit):
    """The row immediately before the leading cut meets."""
    return phase(16*bit)


def initial(c, bits):
    """Starting particle positions with a width-c packed prefix."""
    bits = tuple(bits)
    if c < 44 or c % 2 or not bits or any(bit not in (0, 1) for bit in bits):
        raise ValueError("use an even prefix of at least 44 and a nonempty binary word")
    row = [0]*c
    for i, bit in enumerate(bits):
        q = c+12*i
        row.extend(q+x for x in phase(16*bit-(c-2+2*i)))
    return tuple(row)


def path(c, bits):
    """Read the actual rows through the final terminal activation."""
    bits = tuple(bits)
    row = initial(c, bits)
    yield row
    for _ in range(c-1+2*len(bits)):
        row = step(row)
        yield row
