"""Synchronize separate records of climbs and valley spacings on the paired tape."""

from functools import cache
from typing import NamedTuple

from additive_history import match
from paired_layers import masks, step


class Record(NamedTuple):
    rises: tuple
    durations: tuple
    displacements: tuple
    peak_at_zero: bool
    initial: int


def walks(n):
    """Literal rounded positions by mark, used only to make test inputs."""
    if n < 2 or n % 2:
        raise ValueError('positive even width required')
    m = n//2
    word = (1 << m)-1
    schedule = masks(m)
    result = [[] for _ in range(m)]
    while True:
        phase = (m-1+len(result[0])) % 2
        bits = word
        for path in result:
            site = (bits & -bits).bit_length()-1
            path.append(site+(site-phase) % 2)
            bits &= bits-1
        word = step(word, schedule[phase])
        if len(result[0]) % 2 == 0 and word == (1 << m)-1:
            return result


def observe(paths, j):
    """One code 3a+c per peak. c=0 split, 1 tied and free, 2 blocked."""
    h = paths[j]
    p = len(h)
    rises, durations, displacements = [], [], []
    for t, y in enumerate(h):
        if y <= max(h[t-1], h[(t+1) % p]):
            continue
        a = b = 1
        while h[(t-a-1) % p] < h[(t-a) % p]:
            a += 1
        while h[(t+b+1) % p] < h[(t+b) % p]:
            b += 1
        tied = j+1 < len(paths) and paths[j+1][t] == y
        blocked = j > 0 and paths[j-1][t] == y-2
        assert not blocked or tied
        rises.append(3*a+int(tied)+int(blocked))
        durations.append(a+b)
        displacements.append(a-b)
    return Record(tuple(rises), tuple(durations), tuple(displacements),
                  h[0] > h[1], h[0])


def synchronize(w, rises, spans, peak_at_zero, displacement=False):
    """Return a grammar of (ascent, descent, peak label) on the peak clock."""
    n = w.size[rises]
    if not n or n != w.size[spans]:
        raise ValueError('need one climb and one span per peak')

    @cache
    def reflect(x):
        if w.children[x]:
            l, r = w.children[x]
            return w.join(reflect(r), reflect(l))
        b, c = divmod(w.value[x], 3)
        return w.letter((-3 if displacement else 3)*b-c)

    @cache
    def scale(x):
        if w.children[x]:
            return w.join(*(scale(y) for y in w.children[x]))
        return w.letter(3*w.value[x])

    other = reflect(rises)
    if peak_at_zero:
        other = w.join(w.slice(other, n-1, n), w.slice(other, 0, n-1))
    joint = match(w, rises, other, scale(spans))
    if joint.length != n:
        raise ValueError('incompatible reflected climbs and spans')

    @cache
    def read(x):
        if w.children[x]:
            return w.join(*(read(y) for y in w.children[x]))
        r, s, _ = w.value[x]
        a, c = divmod(r, 3)
        b = abs((s+c)//3)
        if a <= 0 or b <= 0:
            raise ValueError('a slope must have positive length')
        return w.letter((a, b, c))
    return read(joint.triples)


def expand(w, arches, initial, peak_at_zero, m):
    """Produce (rounded height, label or None) in original time on the same grammar."""
    @cache
    def walk(x, h):
        if not 0 <= h <= 3*m:
            raise ValueError('valley outside tape')
        if w.children[x]:
            a, b = w.children[x]
            left, y = walk(a, h)
            right, z = walk(b, y)
            return w.join(left, right), z
        a, b, c = w.value[x]
        if h+a > 3*m or h+a-b < 0:
            raise ValueError('arch outside tape')
        up = [(h+i, None) for i in range(a)]
        down = [(h+a-i, None) for i in range(1, b)]
        return w.build(up+[(h+a, c)]+down), h+a-b

    offset = w.at(arches, 0)[0] if peak_at_zero else 0
    data, last = walk(arches, initial-offset)
    if last != initial-offset:
        raise ValueError('not a closed height walk')
    return w.join(w.slice(data, offset, w.size[data]), w.slice(data, 0, offset))
