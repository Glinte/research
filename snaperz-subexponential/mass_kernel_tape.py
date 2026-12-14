"""Circular rotations on a Dyck tape, including observations across changing times."""

from snaperz import sweep


def encode(x):
    height = 0
    for a in x:
        if type(a) is not int or a < 0:
            raise ValueError("nonnegative occupancies required")
        height += a-1
        if height < 0:
            raise ValueError("negative prefix")
    if height:
        raise ValueError("total mass must equal width")
    return ''.join('1'*a+'0' for a in x)


def decode(w):
    if w and (not w.endswith('0') or set(w)-{'0', '1'}):
        raise ValueError("Dyck word required")
    x = tuple(map(len, w.split('0')[:-1]))
    encode(x)
    return x


def registers(tape):
    """Bit after the first zero weakly to the right of each circular slot."""
    if '0' not in tape or set(tape)-{'0', '1'}:
        raise ValueError("binary tape with a zero required")
    i = tape.index('0')
    u = tape[(i+1) % len(tape)]
    result = ['']*len(tape)
    for k in range(i, i-len(tape), -1):
        if tape[k] == '0':
            u = tape[(k+1) % len(tape)]
        result[k] = u
    return ''.join(result)


def rotate(tape):
    """Rotate the bits following old zeros one place left along that sublist."""
    u = registers(tape)
    return ''.join(u[i] if tape[i-1] == '0' else b for i, b in enumerate(tape))


def inverse_bits(b):
    """Inverse sweep of a Dyck word as an integer, leftmost bit most significant."""
    starts = (b << 1) & ~b
    u = (b ^ (b + (starts << 1))) >> 1
    old = b >> 1
    return ((b & old) | (u & ~old)) >> 1


def packed(n):
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    root = ((1 << n)-1) << n
    b = inverse_bits(root)
    period = 1
    parity = 0
    while b != root:
        parity ^= (b >> 1) & 1
        b = inverse_bits(b)
        period += 1
    return dict(period=period, epsilon=parity, pulses=(1+parity)*period-n+1)


def _choice(policy, prefix):
    bit = policy(prefix) if callable(policy) else policy[len(prefix)]
    if bit not in (0, 1):
        raise ValueError("choose zero or one at each position")
    return bit


def observe(x, policy):
    """Sample successive prefix counts, advancing by zero or one sweep each time."""
    row = encode(x)
    word = ''
    for i in range(len(row)):
        if _choice(policy, word):
            new = rotate('0'+row)[:-1]
            word += str(new[:i+1].count('1')-row[:i].count('1'))
            row = new
        else:
            word += row[i]
    return word


def _extend(prefix, bit):
    """Run one inverse Fredkin scan after appending the supplied bit."""
    z = list(prefix+bit)
    for j in range(len(z)-3, -1, -1):
        if z[j] == '1':
            z[j+1], z[j+2] = z[j+2], z[j+1]
    return ''.join(z)


def restore(word, policy):
    """Recover the initial row from a complete observation word."""
    z = ''
    ticks = 0
    for i, bit in enumerate(word):
        if _choice(policy, word[:i]):
            z = _extend(z, bit)
            ticks += 1
        else:
            z += bit
    x = decode(z)
    for _ in range(ticks):
        x = sweep(x)
    return x


def completions(pattern):
    """Count initial rows for any fixed causal policy. A question mark is unobserved."""
    if len(pattern) % 2 or set(pattern)-{'0', '1', '?'}:
        raise ValueError("even-length pattern over 0, 1 and ? required")
    counts = [1]
    for b in pattern:
        following = [0]*(len(counts)+1)
        for h, n in enumerate(counts):
            if b != '0':
                following[h+1] += n
            if h and b != '1':
                following[h-1] += n
        counts = following
    return counts[0]
