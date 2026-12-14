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
SHORT = "00011011"
SHIELDED = ("0000011011001111", "0000001111001111")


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


def _extensions(start, extra):
    for bits in product(range(2), repeat=extra):
        # The last even bit starts a pair. The final new pair is truncated.
        tail = (start[-1],)+tuple(c for b in bits for c in (b, b))
        yield start+tail[:2*extra]


def _advance(record, word):
    for letter in word:
        if letter == "0":
            if any(record[:2]):
                raise ValueError("the two holds are not free")
            record = record[2:]
        else:
            record = queue_record((1, 1), record)
    return record


def outputs(start, word):
    """All output prefixes of this paired schedule from this initial record."""
    return {_advance(s, word) for s in _extensions(start, word.count("0"))}


def transitions():
    return {(start, word): outputs(start, word)
            for start, words in SCHEDULES.items() for word in words}


def burst_chain():
    """Bound a consecutive run of the only shielded 16-cell burst choice."""
    word = SCHEDULES[BURST][2]
    keep = {BURST}
    sizes = []
    for _ in range(3):
        keep = {y for x in keep for y in _extensions(x, 8)
                if _advance(y, word) in keep}
        sizes.append([len(keep)])
        successors = {x: outputs(x, word) & keep for x in keep}
        while keep:
            smaller = {x for x in keep if successors[x] & keep}
            if smaller == keep:
                break
            keep = smaller
            sizes[-1].append(len(keep))
    return sizes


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


def _build(width, choices, shielded, repeat=False):
    if type(width) is not int or width < 8 or width % 8:
        raise ValueError("base width must be a positive multiple of eight")
    base = (1,)*width
    row = base
    bits = []

    def append(word):
        nonlocal row
        for letter in word:
            if letter == "0":
                for _ in range(2):
                    row = sweep(row)
                    if row[-1]:
                        raise ValueError("unexpected early erasure")
            else:
                row += (1, 1)
            bits.extend((int(letter),)*2)

    if repeat:
        for digit in choices:
            if digit not in (0, 1):
                raise ValueError("binary choices required")
            used = False
            for _ in range(9):
                if queue_record(row) == BURST:
                    append(SCHEDULES[BURST][2])
                else:
                    append(SHIELDED[0 if used else digit])
                    used = True
            if not used:
                raise ValueError("unbroken burst sequence")
    elif shielded:
        target = 0
        for digit in choices:
            if digit not in (0, 1):
                raise ValueError("binary choices required")
            target += 48
            if queue_record(row) == BURST:
                append(SHORT)
            append(SHIELDED[digit])
        while target-len(bits) >= 32:
            append(SHIELDED[0] if queue_record(row) == QUIET else SCHEDULES[BURST][2])
        if target > len(bits):
            append(SHORT)
    else:
        for digit in choices:
            if digit not in (0, 1, 2):
                raise ValueError("ternary choices required")
            append(SCHEDULES[queue_record(row)][digit])
    word = tuple(bits)
    return Transfer(decode(base), right_decode(word), decode(base+word), word)


def transfer(width, choices):
    """Build a balanced 16-cell suffix per ternary choice, for any pile size."""
    return _build(width, choices, False)


def shielded_transfer(width, choices):
    """Use 24 cells per binary choice. The suffix has isolated period dividing 432."""
    return _build(width, choices, True)


def repeating_transfer(width, choices):
    """Use 144 shielded cells per bit while preserving the 18-tick condition."""
    return _build(width, choices, True, repeat=True)


if __name__ == "__main__":
    for (start, word), ends in transitions().items():
        print(start[-3:], word, sorted(x[-3:] for x in ends))
