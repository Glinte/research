"""Snaperz clocks with no physical timestamps on any empty interval."""

from functools import partial

from level_history import (
    LEFT, RIGHT, Check, Frame, Levels, birth, high, high_records,
    invalid_level, left, left_records, next_positive, records, right, right_records,
)
from local_history import inverse


def split_records(previous, row):
    """Keep the original positive levels. Empty sites see two separate words."""
    out = records(previous, row)
    y = inverse(row)
    for i, x in enumerate(row):
        if x:
            del out[i, 0]
        else:
            # At zero the HIGH bit tells whether we will become positive.
            # The right support persists. In the left word RIGHT stores
            # the next left support, and LEFT the current left support.
            out[i, 0] |= int(y[i] > 0)
            out[i, -1] = int(y[i] > 0)
            if i:
                out[i, -1] |= LEFT*bool(row[i-1]) + RIGHT*bool(y[i-1])
    return out


def ends(c):
    return 1 if not next_positive(c) else None


def invalid_zero_right(c):
    return 1 if c & ~3 else None


def invalid_zero_left(c):
    return 1 if c & ~7 else None


def wrong_birth(c, d):
    return 1 if birth(d) == next_positive(c) else None


def wrong_spill(c, d):
    return 1 if not right(c) and not left(c) and right(d) != high(c) else None


# A departure contains the present neighbor, the next state of this
# site, and that of the neighbor. An arrival gives the previous state
# of this site and the current neighbor. No zipping is needed.
def active_left(c, d):
    return 4*left(c) + (2+left(d) if next_positive(c) else 1)


def active_right(c, d):
    return 4*right(c) + (2+right(d) if next_positive(c) else high(c))


def empty_left(c):
    return 4*left(c) + 2*high(c) + right(c)


def empty_right(c):
    return 4*right(c) + 2*high(c) + right(c)


def arrival(c, d, *, step, neighbor):
    return 2*step(c) + neighbor(d)


def outgoing(c, *, target):
    return c & 1 if (c >> 1) & 1 == target else None


def incoming(c, *, source):
    return c & 1 if c >> 1 == source else None


def edge(c, *, neighbor, reverse):
    if c >> 2 == neighbor:
        return 2*(c & 1) + ((c >> 1) & 1) if reverse else c & 3
    return None


# Use stable mapping functions so grammar images are shared across checks.
ARRIVE = [[partial(arrival, step=f, neighbor=g) for g in (left, right)]
          for f in (high, next_positive)]
OUT = [partial(outgoing, target=s) for s in (0, 1)]
IN = [partial(incoming, source=s) for s in (0, 1)]
EDGE = [[partial(edge, neighbor=s, reverse=r) for s in (0, 1)] for r in (0, 1)]


class SplitCheck(Check):
    def horizon(self, size, offers):
        # The head is always positive.
        return self.w.size[offers[0, 1]]

    def select_end(self, word, f, rank):
        """Length through the rank-th end, or one past the word if missing."""
        w, image = self.w, self.image
        if not rank:
            return 0
        if w.size[image(word, f)] < rank:
            return w.size[word]+1
        length = 1
        while w.children[word]:
            a, b = w.children[word]
            k = w.size[image(a, f)]
            if k >= rank:
                word = a
            else:
                word = b
                rank -= k
                length += w.size[a]
        return length

    def split(self, start, empty, active, ticks):
        """Consume alternating runs without expanding or merging them."""
        size = self.w.size
        stacks = (empty, active)
        f = (high_records, ends)

        def complete(runs):
            lengths = tuple(self.select_end(stacks[s], f[s], (runs+(s == start))//2)
                            for s in (0, 1))
            fits = all(lengths[s] <= size[stacks[s]] for s in (0, 1))
            return lengths if fits and sum(lengths) < ticks else None

        # Stop just before the run that contains the last tick.
        lo, hi = 0, ticks
        used = (0, 0)
        while lo+1 < hi:
            mid = (lo+hi)//2
            result = complete(mid)
            if result is None:
                hi = mid
            else:
                lo, used = mid, result
        final = start ^ (lo & 1)
        lengths = list(used)
        lengths[final] += ticks-sum(used)
        if lengths[final] <= size[stacks[final]]:
            return lengths, final
        return None

    def incident(self, start, final, active, empty, side):
        """Read departures and arrivals for one of the two neighbors."""
        w, image = self.w, self.image
        neighbor = (left, right)[side]
        act = (active_left, active_right)[side]
        inactive = (empty_left, empty_right)[side]
        departures = [image(w.slice(empty, 0, w.size[empty]-(final == 0)), inactive),
                      image(active, act, True)]
        if active and not final:
            # Its final positive record here precedes the final tick, so
            # the site empties. Both predicted neighbor bits are known.
            code = act(w.at(active, w.size[active]-1), 0)
            departures[1] = w.join(departures[1], w.letter(code))
        for s, word in enumerate((empty, active)):
            # Between two records on one stack, the previous support
            # before the second record equals the first record's step bit.
            arrivals = image(word, ARRIVE[s][side], True)
            if s != start and word:
                code = 2*start + neighbor(w.at(word, 0))
                arrivals = w.join(w.letter(code), arrivals)
            for origin in (0, 1):
                if not w.equal(image(departures[origin], OUT[s]), image(arrivals, IN[origin])):
                    return None
        return departures

    def prefix(self, first, offers, ticks):
        """Check all records through a physical horizon, returning a Frame on success."""
        if ticks < 1:
            raise ValueError("positive duration required")
        n = max(i for i, b in first)+1
        w, image = self.w, self.image
        full, before, after, counts = {}, {}, {}, {}
        row = [0]*n
        prev = None
        for i in range(n):
            start = int((i, 1) in first)
            parts = self.split(start, offers.get((i, 0), 0), offers.get((i, 1), 0), ticks)
            if not parts:
                return None
            (zeros, need), final = parts
            at_last = final
            for b in range(-1, n+1):
                length = zeros if b <= 0 else need
                if not length:
                    if b <= 0:
                        continue
                    break
                key = i, b
                x = offers.get(key, 0)
                if length > w.size[x] or (key in first and w.at(x, 0) != first[key]):
                    return None
                x = w.slice(x, 0, length)
                invalid = (invalid_zero_left if b == -1 else
                           invalid_zero_right if b == 0 else invalid_level)
                if image(x, invalid):
                    return None
                counts[key] = length
                full[key] = x
                if b > 0:
                    before[key] = w.slice(x, 0, length-at_last)
                    after[key] = w.slice(x, int(key in first), length)
                    if at_last:
                        row[i] = b
                        at_last = high(w.at(x, length-1))
                    need = w.size[image(x, high_records)]
            if need:
                return None

            a = full.get((i, 1), 0)
            zl, zr = full.get((i, -1), 0), full.get((i, 0), 0)
            if (not w.equal(image(zl, high), image(zr, high))
                    or image(a, wrong_birth, True) or image(a, wrong_spill, True)
                    or (a and not start and not birth(w.at(a, 0)))):
                return None
            if (i == 0 and (zeros or image(a, left_records))
                    or i == n-1 and (image(a, right_records) or image(zr, right_records)
                                     or image(a, high_records))):
                return None
            left_side = self.incident(start, final, a, zl, 0)
            right_side = self.incident(start, final, a, zr, 1)
            if left_side is None or right_side is None:
                return None
            if prev is not None:
                for s in (0, 1):
                    for u in (0, 1):
                        if not w.equal(image(prev[s], EDGE[0][u]), image(left_side[u], EDGE[1][s])):
                            return None
            prev = right_side

        if not self.levels(n, first, full, before, after):
            return None
        # The final empty records include one step of lookahead.
        y = inverse(tuple(row))
        for i, x in enumerate(row):
            if not x:
                z = full[i, -1]
                c = w.at(z, w.size[z]-1)
                if high(c) != bool(y[i]) or right(c) != bool(i and y[i-1]):
                    return None
        return Frame(tuple(row), counts)


class SplitLevels(Levels):
    """Keep independently predicted empty and occupied histories."""

    checker = SplitCheck
    encode = staticmethod(split_records)
