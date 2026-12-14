"""Verify the width-69 short error removal in rank-transfer-components.md."""

import re
from collections import Counter, defaultdict

from local_history import inverse


R = 4096
SOURCES = ((1884, 73107), (1051884, 1123107))


def sample():
    """Literal inverse lap, keeping the needed messages and two candidate rows."""
    n = 69
    x = [n] + [0]*(n-1)
    words = {i: bytearray() for i in range(47, 52)}
    profile = bytearray()
    entries = []
    while True:
        t = len(profile)
        if t in (SOURCES[0][0], SOURCES[1][0]):
            entries.append(tuple(x[48:56]))
        for i, word in words.items():
            word.append(2*x[i] + (x[i+1] > 0))
        profile.append(x[52] == 0)
        for i in range(n-2, -1, -1):
            if not x[i]:
                continue
            if x[i+1]:
                x[i] += 1
                x[i+1] -= 1
            else:
                x[i+1] = x[i]-1
                x[i] = 1
        if x[0] == n:
            break
    assert len(profile) == 1125011
    return {i: bytes(word) for i, word in words.items()}, bytes(profile), entries


def sources(left):
    # A packed row at time zero cannot have a 01.
    return (m.span() for m in re.finditer(b"\x01+", left))


def check_cycle(words, entries):
    left = words[47]
    assert tuple((a, c) for a, c in sources(left) if c-a > R) == SOURCES
    (a, c), (b, d) = SOURCES
    assert left[a-R:a] != left[b-R:b]
    assert left[c:c+R] != left[d:d+R]
    assert entries[0] == (2, 0, 2, 1, 3, 0, 0, 0)
    z = entries[0]
    cycle = []
    while z not in cycle:
        assert not z[-1]
        cycle.append(z)
        z = inverse(z)
    assert z == cycle[0] and len(cycle) == 12 and entries[1] == cycle[8]

    # No intervening long source can overwrite the transmitted tuples.
    for i in (49, 50):
        for a, c in sources(words[i-1]):
            if c-a > R:
                assert all(c <= l or a >= r for l, r in SOURCES)


def check_short(words, profile):
    left = words[50]
    padded = left[-R:] + left + left[:R]
    witness = padded[5985:5985+2*R+3]
    counts = Counter()
    groups = defaultdict(Counter)
    predictions = {}
    for a, c in sources(left):
        assert c-a <= R
        key = padded[a:c+2*R]
        marks = profile[a:c]
        covered = any(l <= a and c <= r for l, r in SOURCES)
        if covered and key == witness:
            counts[marks] += 1
        # Coarsening keys by hash can only increase the minimum number of
        # errors. The matching lower bound uses the exact key above.
        group = hash(key)
        groups[group][marks] += 1
        if not covered:
            assert predictions.setdefault(group, marks) == marks
    assert counts == {bytes((0, 0, 1)): 10505, bytes((1, 0, 0)): 10505}
    assert sum(sum(m.values())-max(m.values()) for m in groups.values()) == 10505


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O to enable verification")
    words, profile, entries = sample()
    check_cycle(words, entries)
    check_short(words, profile)
    print("width 69, site 51, radius 4096, 12 states, short errors 10505 -> 0")
