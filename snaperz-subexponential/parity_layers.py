"""Bit-parallel form of the alternating rank layers, low bit on the left."""


def pack(z):
    """Prefix particle parities on the whole Dyck word, given particle gaps."""
    position = word = 0
    for i, gap in enumerate(z):
        if i % 2 == 0:
            word |= ((1 << (gap+1))-1) << position
        position += gap + 1
    return word


def flips(word, rank_parity, mask):
    """Mark the sites toggled in one layer. Use mask=(1<<(2*n-1))-1."""
    a, b, d = word << 2, word << 1, word >> 1
    if rank_parity:
        return b & ~(a | d) & mask
    return a & ~b & d & mask


def parity_count(n):
    """Count layers through the first idle layer, including the idle one."""
    if type(n) is not int or n < 1:
        raise ValueError("expected a positive width")
    word = pack([0]*(n-1) + [n])
    mask = (1 << (2*n-1))-1
    t = 0
    while True:
        t += 1
        moves = flips(word, (n-t) % 2, mask)
        if not moves:
            last = (word ^ (word << 1)) >> (2*n-2) & 1
            epsilon = int(t % 2 == 0 and last)
            return dict(period=t, epsilon=epsilon, pulses=(1+epsilon)*t-n+1)
        word ^= moves
