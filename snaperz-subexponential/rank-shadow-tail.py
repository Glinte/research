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


def early(m, k, words, half):
    """Given the shorter terminal increments 1..P/2, return counts for an early lift."""
    if m < 4 or m % 2 or k < 2 or k % 2:
        raise ValueError("use even m >= 4 and k >= 2")
    a, d = m//2, k//2
    r = a+d
    mid = words.size[half]

    # The larger row d is aligned with the smaller packed idle row zero.
    packed = (1 << r)-1
    schedule = masks(r)
    for q in range(1, d):
        packed = step(packed, schedule[(r+q) % 2])
    tail = tuple(i for i in range(a, 3*r) if packed >> i & 1)
    assert len(tail) == d
    cache = {}

    def drive(word, state, reverse=False):
        if state is None:
            return None
        key = word, state, reverse
        if key in cache:
            return cache[key]
        if words.children[word]:
            left, right = words.children[word]
            if reverse:
                left, right = right, left
            result = drive(right, drive(left, state, reverse), reverse)
        else:
            y, previous, tail = state
            letter = words.value[word]
            assert letter in (-1, 1)
            change = -letter if reverse else letter
            old = a-1 + y - (previous == 1)
            new = a-1 + y - (change == -1)
            moved = move(old, new, (a+y) % 2, tail)
            result = None if moved is None else (y+change, change, moved)
        cache[key] = result
        return result

    def idle(u, state):
        y, previous, tail = state
        x = a-1 + y - (previous == 1)
        if move(x, x, (a+u) % 2, tail) != tail:
            return None
        q = d+u
        parity = int(q % 2 == 1 and tail[-1] == 3*r-3)
        return dict(period=2*q, epsilon=parity, pulses=(1+parity)*2*q-m-k+1)

    state = drive(half, (0, -1, tail))
    if state is None:
        return None
    result = idle(mid, state)
    if result is not None:
        return result
    state = drive(half, state, reverse=True)
    return None if state is None else idle(2*mid, state)


def verify_early():
    from local_history_words import Words
    from rank_cover import step as ordinary
    from snaperz import reference_count

    counts = {n: reference_count(n) for n in range(4, 33, 2)}
    hits = 0
    for m in range(4, 32, 2):
        words = Words()
        row = (0,)*m
        half = 0
        for _ in range(counts[m]['period']//2):
            new = ordinary(row)
            half = words.join(half, words.letter(new[-1]-row[-1]))
            row = new
        for n in range(m+2, 33, 2):
            short, long = tuple(range(m)), tuple(range(n))
            for length in range(1, counts[n]['period']-n+4):
                short, long = ordinary(short), ordinary(long)
                if short[:-1] != long[:m-1]:
                    break
            else:
                raise AssertionError("comparison persisted beyond return")
            expected = counts[n] if counts[n]['period'] == n-3+length else None
            hits += expected is not None
            assert early(m, n-m, words, half) == expected
    assert hits == 12


def verify_ratios():
    from rank_cover import step as ordinary

    equality = set()
    for m in range(3, 64):
        if m == 50:
            continue  # Covered by the exact long cases in rank_shadow.cpp.
        x = ordinary((0,)*m)
        period = 1
        while period < 2048 and x[-1]:
            x = ordinary(x)
            period += 1
        for k in range(1, 39):
            short, long = tuple(range(m)), tuple(range(m+k))
            for length in range(1, HEIGHT+1):
                short, long = ordinary(short), ordinary(long)
                if short[m-2] != long[m-2]:
                    break
            else:
                raise AssertionError("exceeded short comparison cap")
            span = length+m-3
            if m >= 19:
                assert span < period
            elif m == 10:
                assert span <= 4*period
            elif m == 18:
                assert span <= 10*period
                if span == 10*period:
                    equality.add((m, k))
            else:
                assert span <= 2*period
    assert equality == {(18, 24), (18, 37)}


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
    verify_early()
    verify_ratios()
    print("verified the three ramp residues, early lifts through 32 and lifetime ratios")


if __name__ == "__main__":
    main()
