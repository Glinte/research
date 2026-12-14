"""One-column codes for the support counter. See support-alphabet.md.

All inputs describe actual inverse packed laps including the root exactly
once at the start. Decoded letters use the bit order in support_mirror.
"""


def four(piles):
    """Distinguish empty, singleton, larger even and larger odd."""
    return tuple(x if x < 2 else 2+(x & 1) for x in piles)


def from_four(word):
    right = 0  # Packed root.
    result = []
    for t, y in enumerate(word):
        z = word[(t+1) % len(word)]
        if t:
            if y and (y, z) != (1, 1):
                right = int(z >= 2)
            else:
                right |= int(word[t-1] >= 2)
        left = (1+y*right-z) % 2 if y else 0
        result.append(int(y > 0) + 2*right + 4*left)
    return tuple(result)


def three(piles, site):
    """At even width read parity on right members and a cap on left ones."""
    return tuple(min(x, 2) if (site+t) % 2 else (1+(x & 1) if x else 0)
                 for t, x in enumerate(piles))


# Each token covers two ticks, beginning on the right member.
Z, E0, E1, O0, O1 = range(5)


def tokens(word, site):
    for t in range(site % 2, len(word), 2):
        x, y = word[t], word[(t+1) % len(word)]
        if x == 0:
            yield Z
        elif x == 1:
            yield E0 + (y == 2)
        else:
            yield O0 + (y != 0)


def pack(events):
    """Replace O1 followed by an odd letter by a forbidden pair."""
    events = iter(events)
    for symbol in events:
        if symbol != O1:
            yield symbol
            continue
        second = next(events, None)
        if second not in (O0, O1):
            raise ValueError("O1 needs a following odd pile")
        yield E0 if second == O0 else E1
        yield Z


def unpack(symbols):
    for t, x in enumerate(symbols):
        if x in (E0, E1) and t+1 < len(symbols) and symbols[t+1] == Z:
            yield O1
        elif t and x == Z and symbols[t-1] in (E0, E1):
            yield O0 if symbols[t-1] == E0 else O1
        else:
            yield x


def binary(piles, site):
    """One bit per tick on a packed lap of even width."""
    events = tokens(three(piles, site), site)
    return tuple(bit for x in pack(events) for bit in (x >> 1, x & 1))


def from_tokens(events, site):
    """Expand tokens into the support triples, then fill zero stretches."""
    events = tuple(events)
    n = 2*len(events)
    result = [0]*n
    for j, x in enumerate(events):
        t = 2*j + site % 2
        if x != Z:
            result[t] = 1 + 2*(x in (E1, O1)) + 4*(x in (O0, O1))
        if x in (E0, E1, O1):
            nxt = events[(j+1) % len(events)]
            result[(t+1) % n] = 3 + 4*(nxt in (O0, O1))
    right = 0
    for t in reversed(range(n)):
        if result[t] & 1:
            right = result[t] & 2
        else:
            result[t] = right
    return tuple(result)


def from_binary(bits, site):
    pairs = tuple(2*a+b for a, b in zip(bits[::2], bits[1::2]))
    return from_tokens(unpack(pairs), site)
