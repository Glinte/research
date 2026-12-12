"""Erodible K-fixed words admitting independent ordinary concatenations.

See orbit-lift-packets.md. A six-mark periodic pattern transmits a
disturbance at the largest possible speed in mark coordinates. This
delays the first terminal contact while retaining rapid contacts at
every rank. Costs are polynomial in the output width.
"""

from itertools import product

from facilitated_sweep import layers, scheduled
from orbit_lift_endpoints import BLOCKS, local_deadlines, positions
from paired_layers import lift


WAVE = (0, 2, 1, 0, 0, 2)


def wave_source(bits, repeats):
    """Alternating-layer gap state with a free prefix and a periodic end."""
    bits = tuple(bits)
    if any(b not in (0, 1) for b in bits) or type(repeats) is not int or repeats < 1:
        raise ValueError("use binary data and a positive number of repeats")
    prefix = BLOCKS[0]+tuple(v for b in bits for v in BLOCKS[b])+BLOCKS[0]
    depth = prefix+WAVE*repeats
    return lift(sum(1 << (3*j-a) for j, a in enumerate(depth)), 1)


def prefix_certificate():
    """Check all short windows needed at the modified right boundary."""
    checked, latest = 0, 0
    for length in range(5):
        for bits in product(range(2), repeat=length):
            for repeats in (1, 2):
                size = 8*(2+length)
                z = wave_source(bits, repeats)
                deadlines = local_deadlines(z, 8)[:size]
                if None in deadlines:
                    raise AssertionError((bits, repeats, deadlines))
                latest = max(latest, max(deadlines))
                u, v = layers(len(z))
                for expected in (2, 1, 0, 0):
                    if size-2-positions(z)[size-2] != expected:
                        raise AssertionError((bits, repeats, expected))
                    z = scheduled(scheduled(z, u), v)
                checked += 1
    return checked, latest


def reflected_sample(z, delay):
    """Sample I^delay rho^(-1) z using K symmetry of a V-fixed z."""
    if not z or len(z) % 2 or type(delay) is not int or delay < 0:
        raise ValueError("positive even width and nonnegative delay required")
    u, v = layers(len(z))
    if scheduled(z, v) != z:
        raise ValueError("V must be idle")
    x = [0]*len(z)
    for t in range(delay+len(z)//2):
        if t >= delay:
            i = len(z)-2-2*(t-delay)
            p = positions(z)
            x[p[i]] += 1
            x[p[i+1]] += 1
        z = scheduled(scheduled(z, u), v)
    return tuple(x)


def packet(b, bits):
    """A width-3b prefix for any staggered K-fixed right block of width b."""
    bits = tuple(bits)
    if type(b) is not int or b <= 0 or b % 24 or len(bits) != b//4-2:
        raise ValueError("width must be a positive multiple of 24 with b/4-2 bits")
    return reflected_sample(wave_source(bits, b//12), b//2)


def concatenate(b, data):
    """Attach successive free packets to R_b, from the smallest outward."""
    if type(b) is not int or b <= 0 or b % 24:
        raise ValueError("width must be a positive multiple of 24")
    z = (b,)+(0,)*(b-1)
    for bits in data:
        z = packet(len(z), bits)+z
    return z
