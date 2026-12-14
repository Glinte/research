"""Short-gap delay test for a consecutive run of physical sections."""

from itertools import accumulate


def markers(words, h, jump, weight=438):
    """Mark long gaps, forcing the first in Z and the last in Y."""
    z, y = [], []
    for word in words:
        if len(word) < 2 or sum(word) != weight or not set(word) <= {h, h + jump}:
            raise ValueError("invalid section")
        z.extend(int(i == 0 or x > h) for i, x in enumerate(word))
        y.extend(int(i == len(word) - 1 or x > h) for i, x in enumerate(word))
    return z, y


def min_delay(z, y, low=2):
    """Least s >= low with Z[s:] equal to Y[:len(Z)-s], allowing empty overlap."""
    if len(z) != len(y):
        raise ValueError("unequal marker lengths")
    # Prefix function of Y followed by the part of Z allowed to overlap it.
    word = [*y, None, *z[low:]]
    match = [0] * len(word)
    for i in range(1, len(word)):
        k = match[i - 1]
        while k and word[i] != word[k]:
            k = match[k - 1]
        if word[i] == word[k]:
            k += 1
        match[i] = k
    return max(low, len(z) - match[-1])


def phases(words, h, jump, s, weight=438):
    """Check the shifted phase identity when both endpoint gaps are short."""
    if s < 2 or any(w[0] != h or w[-1] != h for w in words):
        raise ValueError("need short endpoint gaps and a delay of at least two")
    z, y = markers(words, h, jump, weight)
    if z[s:] != y[: max(0, len(z) - s)]:
        raise ValueError("incompatible delay")
    q = sum(z[:s]) - 1
    positions = [i for i, mark in enumerate(z) if mark]
    coordinates = [h * i + jump * t for t, i in enumerate(positions)]
    stride = h * s + jump * q
    modulus = weight + jump
    boundaries = set(accumulate(map(len, words), initial=0))
    for t, coordinate in enumerate(coordinates):
        boundary = coordinate % modulus == 0
        assert boundary == (positions[t] in boundaries)
        if t and t + q < len(positions):
            assert positions[t + q] == positions[t] + s - boundary
            assert coordinates[t + q] == coordinate + stride - h * boundary
    return q, coordinates
