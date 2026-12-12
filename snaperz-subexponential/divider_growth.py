"""Half-aligned pulse words of the ordinary forward base-four divider.

Entry x in a cyclic list stands for a gap of 4+6*x slots. Follow two
digits at a time, keeping every output pulse on the original parity.
"""

SEED = (0, 0, 3, 0, 0, 0, 2, 0)
SEED_GAPS = (0, 0, 0, 0, 0, 7, 0, 0, 0, 0, 7)


def period(gaps):
    """Known input state period in slots."""
    return 4*len(gaps)+6*sum(gaps)


def _check(gaps):
    if (len(gaps) % 2 == 0 or period(gaps) % 16
            or any(type(a) is not int or a < 0 for a in gaps)):
        raise ValueError("use odd many nonnegative gaps summing to a multiple of 16 slots")


def transfer(gaps, phase=0, carry=0, laps=4):
    """Two-digit lift. The chosen laps must close both registers."""
    m = len(gaps)
    if (not m or any(type(a) is not int or a < 0 for a in gaps)
            or phase not in range(4) or carry not in (0, 1)
            or type(laps) is not int or laps < 1 or laps*m % 4):
        raise ValueError("invalid input to pair transfer")
    out = []
    initial = carry
    for i in range(phase, phase+laps*m, 4):
        zeros, carry = divmod(3*gaps[i % m]+carry, 2)
        out.extend([0]*zeros)
        out.append(2+gaps[(i+1) % m]+gaps[(i+2) % m]+gaps[(i+3) % m])
    if carry != initial:
        raise ValueError("second digit has not returned")
    return tuple(out)


def profile(gaps):
    """Eight parity buckets, sufficient to select all growing phases."""
    _check(gaps)
    v = [0]*8
    pos = -2
    m = len(gaps)
    for i in range(0, 4*m, 4):
        pos += 2+3*gaps[i % m]
        v[pos % 8] ^= (gaps[(i+1) % m]+gaps[(i+2) % m]+gaps[(i+3) % m]) % 2
    return tuple(v)


def options(gaps):
    """List (first carry, second phase) choices giving factor 8 and odd count."""
    v = profile(gaps)
    return [(c, r) for c in range(2) for r in range(4)
            if v[2*r-c] != v[2*r+1-c]]


def extend(gaps, carry, phase):
    """Adjoin four digits. The first chosen gap starts the input list."""
    if (carry, phase) not in options(gaps):
        raise ValueError("nongrowing choice")
    return transfer(transfer(gaps, carry=carry), phase=phase, laps=2)


def populations(gaps, depth):
    """Count all growing paths, retaining equivalent rotations separately."""
    if type(depth) is not int or depth < 0:
        raise ValueError("nonnegative depth required")
    total = [0]*(depth+1)
    dead = [0]*(depth+1)

    def visit(x, i):
        total[i] += 1
        choices = options(x)
        if not choices:
            dead[i] += 1
        if i < depth:
            for c, r in choices:
                visit(extend(x, c, r), i+1)

    visit(gaps, 0)
    return total, dead
