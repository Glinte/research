"""Finite checks for the six extra particles in rank-shadow-tail.md."""

from itertools import combinations

from paired_layers import masks, step

HEIGHT = 5116
SURVIVORS = {(1, 2, 7), (1, 5, 6), (2, 4, 5), (2, 4, 6), (2, 6, 7)}
CROSSING = {50: (1, 5, 6), 82: (1, 4, 7), 18: (1, 3, 7)}


def move(x, following, parity, tail):
    """Update the tail from only the old and new rightmost prefix site."""
    if following == x+1 and tail[0] == x+1:
        return None
    out = []
    for y in tail:
        left = y - ((y-parity) % 2)
        partner = 2*left+1-y
        control = left-1 in tail or left-2 in tail or 1 <= left-x <= 2
        if left > x and control and partner not in tail:
            y = partner
        out.append(y)
    return tuple(out)


def triples():
    return [s for s in combinations(range(1, 10), 3) if s[0] <= 3 and s[1] <= 6]


def sample(m):
    """Sample the shorter trajectory from the packed tape to the end of the test."""
    a = m//2
    word = (1 << a)-1
    schedule = masks(a+3)
    trajectory = [word]
    for u in range(1, m-2+HEIGHT+1):
        word = step(word, schedule[(a+u) % 2])
        trajectory.append(word)
    return trajectory


def check_step(prefix, after, phase, mask, tail):
    """Check the small machine against the full tape, including the first fault."""
    x = prefix.bit_length()-1
    y = after.bit_length()-1
    out = move(x, y, phase, tail)
    full = step(prefix | sum(1 << i for i in tail), mask)
    if full & ((1 << (y+1))-1) != after:
        assert out is None
    else:
        assert out is not None
        assert full == after + sum(1 << i for i in out)
    return out


def verify(m):
    a = m//2
    top = 3*a-3
    t = m-2
    tape = sample(m)
    schedule = masks(a+3)
    assert tape[t].bit_length() == top+1

    def test(tail, first, last, direction):
        tail = tuple(top+j for j in tail)
        for u in range(first, last+direction, direction):
            phase = (a+u) % 2
            before = tape[u-1] if u > 0 else tape[-u]
            after = tape[u] if u >= 0 else tape[-1-u]
            if direction < 0:
                before, after = after, before
            tail = check_step(before, after, phase, schedule[phase], tail)
            if tail is None:
                return u, None
        return None, tuple(j-top for j in tail)

    assert len(triples()) == 55
    accepted = set()
    for tail in triples():
        fault, _ = test(tail, t+1, t+HEIGHT, 1)
        if fault is None:
            accepted.add(tail)
        if tail in {(1, 4, 7), (1, 3, 7)}:
            assert fault == t+456
    assert accepted == SURVIVORS

    for tail in accepted:
        fault, final = test(tail, t, -t, -1)
        if tail == (1, 5, 6):
            assert fault is None and final == CROSSING[m % 96]
        else:
            assert fault == -1


def main():
    if not __debug__:
        raise RuntimeError("run without -O so the certificate checks are enabled")
    for m in (146, 178, 210):
        verify(m)
    print("verified all 55 triples and the three ramp residues")


if __name__ == "__main__":
    main()
