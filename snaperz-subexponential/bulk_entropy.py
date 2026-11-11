"""Exact certificates for the bulk gap-shift subsystem and its laws.

These are infinite/periodic-boundary models, not canonical counters.
The finite ring coding uses constant adjusted labels from ring-transport.
"""

from fractions import Fraction


def _level(level):
    if type(level) is not int or level < 2:
        raise ValueError('integer background level at least two required')
    return level


def _alpha(alpha):
    if isinstance(alpha, bool):
        raise ValueError('probability strictly between zero and one required')
    alpha = Fraction(alpha)
    if not 0 < alpha < 1:
        raise ValueError('probability strictly between zero and one required')
    return alpha


def encode_ring(holes, level=2):
    """Encode a cyclic gap word, including the all-zero hole word."""
    level, holes = _level(level), tuple(holes)
    if not holes or any(type(h) is not int or h not in (0, 1) for h in holes):
        raise ValueError('nonempty binary word required')
    n = len(holes)
    if any(holes[i] and (holes[(i + 1) % n] or holes[(i + 2) % n])
           for i in range(n)):
        raise ValueError('cyclic ones must have distance at least three')
    return tuple(level * (1 - h) - holes[i - 1] for i, h in enumerate(holes))


def renewal_law(alpha, level=2):
    """Exact stationary chain, density and entropy coefficient.

    Entropy is entropy_weight * H_b(alpha), in nats if H_b uses log.
    No floating-point entropy value is substituted for this identity.
    """
    alpha, level = _alpha(alpha), _level(level)
    scale = 1 + 2 * alpha
    delta = alpha / scale
    return dict(alpha=alpha, level=level,
                transition=((1 - alpha, 0, alpha), (1, 0, 0), (0, 1, 0)),
                stationary=(1 / scale, alpha / scale, alpha / scale),
                hole_density=delta, mean_occupancy=level - (level + 1) * delta,
                mean_flux=(level + 1) * delta - 1,
                entropy_weight=1 / scale)


def law_at_density(density):
    if isinstance(density, bool):
        raise ValueError('rational density greater than one required')
    density = Fraction(density)
    if density <= 1:
        raise ValueError('rational density greater than one required')
    level = density.numerator // density.denominator + 1
    alpha = (level - density) / (2 * density - level + 1)
    return renewal_law(alpha, level)


def cylinder_probability(bits, alpha):
    """Stationary probability of a finite emitted hole word, exactly."""
    law, bits = renewal_law(alpha), tuple(bits)
    if any(type(bit) is not int or bit not in (0, 1) for bit in bits):
        raise ValueError('binary word required')
    alpha = law['alpha']
    weights = law['stationary']
    for bit in bits:
        free, one, two = weights
        if bit:
            weights = (Fraction(0), Fraction(0), free * alpha)
        else:
            weights = (free * (1 - alpha) + one, two, Fraction(0))
    return sum(weights)


def local_identity_certificate():
    """All allowed four-bit cones, checked as affine expressions in c.

    A pair (a,b) denotes a*c+b. Positivity follows from c>=2 and the
    admitted gaps; the coefficient identity therefore proves all levels.
    """
    rows = []
    for integer in range(16):
        h = tuple((integer >> i) & 1 for i in range(4))
        if any(h[i] and h[j] for i in range(4)
               for j in range(i + 1, min(4, i + 3))):
            continue
        values = tuple((1 - h[i], -h[i - 1]) for i in range(1, 4))
        currents = tuple((values[i][0] * h[i + 2],
                          values[i][1] * h[i + 2] - (1 - h[i + 1]))
                         for i in range(2))
        output = tuple(values[1][j] + currents[0][j] - currents[1][j]
                       for j in range(2))
        assert output == values[2]
        rows.append(dict(holes=h, input_affine=values,
                         output_affine=output, shifted_affine=values[2]))
    return tuple(rows)


def cyclic_word_count(width):
    """trace(M**width) via binary powering of a three-by-three matrix.

    The exact output has O(width) bits; this is not logarithmic bit work
    in a binary-supplied width.
    """
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')

    def multiply(a, b):
        return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(3))
                           for j in range(3)) for i in range(3))

    power = ((1, 0, 1), (1, 0, 0), (0, 1, 0))
    result = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    while width:
        if width & 1:
            result = multiply(result, power)
        width >>= 1
        if width:
            power = multiply(power, power)
    return sum(result[i][i] for i in range(3))
