"""Check nested excursion durations without recording the intervening stays."""

from typing import NamedTuple

from additive_history import match
from rank_history import (
    BLANK,
    FAR,
    NESTED,
    OUTER,
    VISIT,
    Arcs,
    D,
    U,
    Visit,
    decode_visit,
    far_move,
    opening,
)


def letters(records):
    """Use only the current forward departure row."""
    pos = {i: j for i, j in records}
    out = {}
    for (i, j), c in records.items():
        out[i, j] = Visit(c.move, c.right, 0)
        if (start := opening(c)) is not None:
            out[i, j, "duration"] = start
            if start == NESTED:
                out[i, j, "siblings"] = U
        if c.move == D and c.right == FAR and i and pos[i-1] == j-1:
            out[i, j, "siblings"] = D
        y = pos.get(i+1, j)
        for q in range(j+1, y):
            out[i, q, "duration"] = VISIT
            if q+1 < y:
                out[i, q, "siblings"] = BLANK
    return out


class Parts(NamedTuple):
    head: int = 0
    cut: bool = False
    inside: int = 0
    tail: int = 0


def groups(w, root, weight):
    """Letters have nonnegative weights. None ends a group, possibly empty."""
    cache = {0: Parts()}

    def scan(x):
        if x not in cache:
            if not w.children[x]:
                k = weight(w.value[x])
                result = Parts(cut=True) if k is None else Parts(k)
            else:
                left, right = map(scan, w.children[x])
                if not left.cut:
                    result = right._replace(head=left.head+right.head)
                elif not right.cut:
                    result = left._replace(tail=left.tail+right.head)
                else:
                    seam = w.letter(left.tail + right.head)
                    result = Parts(left.head, True,
                                   w.join(w.join(left.inside, seam), right.inside),
                                   right.tail)
            cache[x] = result
        return cache[x]

    a = scan(root)
    if a.cut:
        return w.join(w.letter(a.head), a.inside), a.tail
    return 0, a.head


def boundaries(prev, c):
    if c == U or (prev == U and c == D):
        return c
    return None


def moves(c):
    return None if c == BLANK else c


def child_time(c):
    return None if c == D else c


def split_child(prev, c):
    return 1 if prev == D and c == BLANK else None


def close(c):
    return 1 if c == D else None


class Siblings(Arcs):
    """Keep the duration projection and replace the split depth projection."""

    def check_lengths(self, first, children, clock, partial, image):
        w = self.w
        # The first word counts children and stays in two separate digits.
        base = w.size[first]+1
        counts, tail = groups(w, first, lambda c: None if c == D else base if c == U else 1)
        sums, inner = groups(w, children, lambda c: None if c == D else 1)

        # The first opener is at position zero. Every further opener closes
        # the previous group, so the resulting counts omit the opener tick.
        padded = clock if partial else w.join(clock, w.letter(OUTER))
        times, last = groups(w, padded, lambda c: 1 if c == VISIT else None)
        times = w.slice(times, 1, w.size[times])
        if (not partial and (tail or inner)) or last != tail % base + inner:
            return False
        if not w.equal(image(counts, lambda x: int(x >= base)),
                       image(times, lambda x: int(x != 1))):
            return False
        # Without children the only possible first-level motion is D.
        if image(counts, lambda x: 1 if 0 < x < base else None):
            return False
        a = image(counts, lambda x: 1+x % base if x >= base else None)
        c = image(times, lambda x: x if x != 1 else None)
        return (w.size[a] == w.size[sums] == w.size[c] and
                match(w, a, sums, c).length == w.size[c])

    def read(self, n, data, counts, offers, image):
        w = self.w

        def take(key, total):
            old, offer = data.get(key, 0), offers.get(key, 0)
            k = total-w.size[old]
            if not 0 <= k <= w.size[offer]:
                return None
            if k:
                counts[key] = k
                data[key] = w.join(old, w.slice(offer, 0, k))
            return data.get(key, 0)

        waits = {}
        for i in range(1, n-1):
            nested = 0
            for j in range(1, i+1):
                start = image(data.get((i, j), 0), opening)
                first = image(data.get((i, j-1), 0), far_move)
                # Drop all stays and every D closing an empty family.
                skeleton = image(w.join(w.letter(D), first), boundaries, True)
                extra = w.size[image(skeleton, close)]
                children = take((i, j-1, "siblings"), w.size[nested]+extra)
                if (children is None or not w.equal(image(children, moves), skeleton)
                        or not w.equal(image(children, child_time), nested)
                        or image(children, split_child, True)):
                    return None

                partial = w.size[start]-w.size[image(first, close)]
                if partial not in (0, 1):
                    return None
                length = w.size[start]+w.size[first]+w.size[nested]-w.size[image(nested, moves)]
                clock = take((i, j, "duration"), length)
                if clock is None or image(clock, lambda c: 1 if c not in (OUTER, NESTED, VISIT) else None):
                    return None
                end = VISIT if partial else OUTER
                flat = image(w.join(clock, w.letter(end)), decode_visit, True)
                arc = self.scan(flat, j)
                if (arc is None or not w.equal(start, arc.starts) or
                        not self.check_lengths(first, children, clock, partial, image)):
                    return None
                waits[i, j, "arc"] = arc.waits
                nested = arc.nested
            if nested:
                return None
        return waits
