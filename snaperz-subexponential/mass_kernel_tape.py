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


_BITS = {'-': '00', '0': '01', '+': '11'}
_LETTER = {pair: c for c, pair in _BITS.items()}


def _expand(path):
    return ''.join(_BITS[c] for c in path)


def _collapse(w):
    return ''.join(_LETTER[w[i:i+2]] for i in range(0, len(w), 2))


def _validate(path):
    if (not path or len(path) % 2 or set(path)-set(_BITS)
            or path[0] == '-' or (path[0] == '+' and path[-1] != '-')):
        raise ValueError("nonempty even native path required")
    height = 0
    for i, c in enumerate(path):
        if c == '-' and (not height or (i-height) % 2):
            raise ValueError("invalid downstep")
        if c == '0' and path[0] == '+' and not height:
            raise ValueError("horizontal step at zero in the staggered sector")
        height += (c == '+')-(c == '-')
    if height:
        raise ValueError("nonzero final height")


def native_path(x):
    """Three-letter code for a native row. A leading + marks the staggered sector."""
    w = encode(x)
    for v in (w, '0'+w[:-1]):
        try:
            path = _collapse(v)
            _validate(path)
        except (ValueError, KeyError):
            continue
        if _native_row(path) == tuple(x):
            return path
    raise ValueError("native even row required")


def _native_row(path):
    w = _expand(path)
    return decode(w if path[0] == '+' else w[1:]+'0')


def _region(s):
    """Output at a minus and the following word up to the next minus."""
    if not s:
        return '-'
    j = s.rfind('0')
    if j < 0:
        return '00'+s[1:]
    if s[0] == '+':
        return '0'+s[:j]+'-'+s[j+1:]
    return '-+'+s[1:j]+'-'+s[j+1:]


def native_step(path):
    """Inverse ordinary tick by independent regions in a three-letter path."""
    _validate(path)
    v = ''.join(_region(s) for s in path.split('-'))
    return v[1:] if path[0] == '0' else v[:-1]


def native_observe(x, policy):
    """Read successive Motzkin heights, optionally taking two sweeps before each."""
    path = native_path(x)
    height = 0
    word = ''
    for i in range(len(path)):
        if _choice(policy, word):
            path = native_step(native_step(path))
        next_height = path[:i+1].count('+')-path[:i+1].count('-')
        word += '-0+'[next_height-height+1]
        height = next_height
    return word


def native_restore(word, policy):
    _validate(word)
    staggered = word[0] == '+'
    prefix = ''
    ticks = 0
    for i, c in enumerate(word):
        if _choice(policy, word[:i]):
            ticks += 2
            if not staggered and i == 0:
                prefix = '01'
                continue
            pair = '10' if c == '0' and word[:i].count('0') % 2 else _BITS[c]
            v = prefix if staggered else prefix[1:]
            v = _extend(_extend(v, pair[0]), pair[1])
            prefix = v if staggered else '0'+v
        else:
            prefix += _BITS[c]
    row = _native_row(_collapse(prefix))
    for _ in range(ticks):
        row = sweep(row)
    return row


def native_completions(pattern, staggered):
    if not pattern or len(pattern) % 2 or set(pattern)-set('-0+?'):
        raise ValueError("nonempty even pattern over -, 0, + and ? required")
    counts = [1]
    for i, b in enumerate(pattern):
        following = [0]*(len(counts)+1)
        for h, n in enumerate(counts):
            if b in '+?' and (i or staggered):
                following[h+1] += n
            if b in '0?' and (h or not staggered):
                following[h] += n
            if b in '-?' and h and not (i-h) % 2:
                following[h-1] += n
        counts = following
    return counts[0]
