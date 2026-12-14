"""Transmit a wall increment through selected balanced suffixes by inverse sweeps."""

from itertools import product
from typing import NamedTuple

from arithmetic_return_family import inverse_sweep
from peak_gap_code import decode
from snaperz import sweep


QUIET = (0,)*18
BURST = (0,)*15+(1,)*3
SCHEDULES = {
    QUIET: ("0000111100001111", "0000011110001111", "0000001111001111"),
    BURST: ("0000111100001111", "0001101100001111", "0000110010011111"),
}


def queue_record(x, incoming=QUIET):
    """Erasure record of a suffix driven by the indicated arrivals."""
    out = []
    for bit in incoming:
        x = sweep((1,)*bit+x)
        drop = int(bool(x) and bool(x[-1]))
        out.append(drop)
        if drop:
            x = x[:-1]
    return tuple(out)


def transitions():
    """All output prefixes under the paired erasure promise."""
    result = {}
    for start, words in SCHEDULES.items():
        for word in words:
            ends = set()
            for bits in product(range(2), repeat=8):
                # Bits 18 and 19 agree. Then come seven pairs and one bit.
                tail = (start[-1],)+tuple(c for b in bits for c in (b, b))
                record = start+tail[:16]
                for letter in word:
                    if letter == "0":
                        if any(record[:2]):
                            raise ValueError("the two holds are not free")
                        record = record[2:]
                    else:
                        record = queue_record((1, 1), record)
                ends.add(record)
            result[start, word] = ends
    return result


def right_code(z):
    """Read the schedule presented to the moving pile from its right."""
    bits = []
    while z:
        if z[0]:
            bits.append(0)
            z = inverse_sweep(z)
            z = (z[0]-1,)+z[1:]
        else:
            bits.append(1)
            z = inverse_sweep(z[1:])
    return tuple(bits)


def right_decode(bits):
    """Invert the right schedule. Every nonempty schedule ends with a one."""
    z = ()
    for bit in reversed(bits):
        if bit == 1:
            z = (0,)+sweep(z)
        elif bit == 0 and z:
            z = sweep((z[0]+1,)+z[1:])
        else:
            raise ValueError("use a binary word ending in one or the empty word")
    return z


class Transfer(NamedTuple):
    prefix: tuple
    suffix: tuple
    endpoint: tuple
    schedule: tuple


def transfer(width, choices):
    """Build a balanced 16-cell suffix per ternary choice, for any pile size."""
    if type(width) is not int or width < 8 or width % 8:
        raise ValueError("base width must be a positive multiple of eight")
    base = (1,)*width
    row = base
    bits = []
    for digit in choices:
        if digit not in (0, 1, 2):
            raise ValueError("ternary choices required")
        for letter in SCHEDULES[queue_record(row)][digit]:
            if letter == "0":
                for _ in range(2):
                    row = sweep(row)
                    if row[-1]:
                        raise ValueError("unexpected early erasure")
            else:
                row += (1, 1)
            bits.extend((int(letter),)*2)
    word = tuple(bits)
    return Transfer(decode(base), right_decode(word), decode(base+word), word)


if __name__ == "__main__":
    for (start, word), ends in transitions().items():
        print(start[-3:], word, sorted(x[-3:] for x in ends))
