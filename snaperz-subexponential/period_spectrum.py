"""A single bounded-occupancy program with a full interval of period multipliers."""

from frontier_circuit import Circuit
from frontier_six import clock


def counter(bits):
    """Interleave counter x, fixed modulus y, and workspace a, low bits first."""
    if type(bits) is not int or bits < 1:
        raise ValueError("positive number of bits required")
    x = range(0, 3*bits, 3)
    y = range(1, 3*bits, 3)
    a = range(2, 3*bits, 3)
    carry = [(x[0], a[0])]
    carry.extend((a[i-1], x[i], a[i]) for i in range(1, bits))

    # Increment x. Uncompute each carry before changing its inputs.
    gates = carry[:-1]
    for i in reversed(range(1, bits)):
        gates.extend(((a[i-1], x[i]), carry[i-1]))
    gates.append((x[0],))

    # Transpose 0 and y. The two equality tests cancel when y=0.
    # Toggle a[-1] on exactly this two-point set, using the other
    # workspace bits for prefix ANDs of the matching bits.
    mark = []
    for use_y in (False, True):
        compute = []
        for i in range(bits):
            if use_y:
                compute.append((y[i], x[i]))
            compute.append((x[i],))
            if i+1 < bits:
                compute.append(carry[i])
        mark.extend(compute)
        mark.append(carry[-1])
        mark.extend(reversed(compute))
    gates.extend(mark)

    # Copy the flag down the line to keep all gate spans bounded.
    copy = [(a[i], a[i-1]) for i in reversed(range(1, bits))]
    gates.extend(copy)
    gates.extend((a[i], y[i], x[i]) for i in range(bits))
    gates.extend(reversed(copy))
    gates.extend(reversed(mark))
    return Circuit(3*bits, tuple(gates))


def data(bits, period, value=0):
    """Clean input with x=value. A zero modulus encodes period 2**bits."""
    if type(bits) is not int or bits < 1:
        raise ValueError("positive number of bits required")
    if type(period) is not int or not 1 <= period <= 2**bits:
        raise ValueError("period must lie in [1,2**bits]")
    if type(value) is not int or not 0 <= value < 2**bits:
        raise ValueError("counter value out of range")
    return tuple(bit for i in range(bits) for bit in (value >> i & 1, period >> i & 1, 0))


def spectrum(bits):
    """Width, common period factor, and number of consecutive multiples."""
    timing = clock(counter(bits))
    return timing.width, timing.period_factor, 1 << bits


def padding(size):
    """Period-three silent padding of any size at least four, in run form."""
    if type(size) is not int or size < 4:
        raise ValueError("at least four padding cells required")
    blocks, r = divmod(size, 4)
    last = (1, 2, 1, 0) if not r else (1, 2, 2, 0) + (1,)*(r-1) + (0,)
    if blocks > 1:
        yield (1, 2, 1, 0), blocks-1
    yield last, 1
