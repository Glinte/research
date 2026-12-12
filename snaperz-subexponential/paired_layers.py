"""One layer of facilitated binary swaps per round at even widths."""


def masks(m):
    """Bond starts of each parity on the 3m-site interval."""
    end = 3*m-1
    even = ((1 << (end + end % 2))-1)//3
    return even, (even << 1) & ((1 << end)-1)


def swaps(word, mask):
    """Return left sites of nontrivial swaps, given active bond starts."""
    return ((word << 1) | (word << 2)) & (word ^ (word >> 1)) & mask


def step(word, mask):
    return word ^ (3*swaps(word, mask))


def lift(word, phase):
    """Decode a 2-Dyck word with bond phase into alternating-layer gaps."""
    sites = [i for i in range(word.bit_length()) if word >> i & 1]
    m = len(sites)
    if not m or any(s > 3*j for j, s in enumerate(sites)):
        raise ValueError("expected a nonempty 2-Dyck word")
    result = []
    for s, t in zip(sites, sites[1:] + [3*m]):
        c = t-s-1
        a = int(c > 0 and s % 2 != phase)
        result.extend((a, c-a))
    return tuple(result)


def paired_count(n):
    if type(n) is not int or n < 2 or n % 2:
        raise ValueError("expected a positive even width")
    m = n//2
    word = (1 << m)-1
    schedule = masks(m)
    q = 0
    while True:
        moves = swaps(word, schedule[(m-1+q) % 2])
        q += 1
        if not moves:
            last = (word >> (3*m-3)) & 1
            epsilon = q % 2 & last
            return dict(period=2*q, epsilon=epsilon,
                        pulses=(1+epsilon)*2*q-n+1)
        word ^= 3*moves
