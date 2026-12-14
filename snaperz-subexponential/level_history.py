"""Snaperz inverse histories, recorded on separate clocks at each pile height."""

from typing import NamedTuple

from local_history import Predictor, Work, inverse
from local_history_words import Words


HIGH = 1  # more than this level, so the next level also sees this tick
RIGHT = 2
LEFT = 4
BIRTH = 8  # previously empty site


def records(previous, row):
    """Emit the 2n letters of one tick on a row of mass n."""
    result = {}
    for i, x in enumerate(row):
        flags = RIGHT if i+1 < len(row) and row[i+1] else 0
        result[i, 0] = flags | (x > 0)
        if i and row[i-1]:
            flags |= LEFT
        if not previous[i]:
            flags |= BIRTH
        for b in range(1, x+1):
            result[i, b] = flags | (x > b)
    return result


# A projection emits one symbol or, on None, erases its input. Arguments to
# two-letter projections are consecutive records of a single clock.
def high(c):
    return int(bool(c & HIGH))


def right(c):
    return int(bool(c & RIGHT))


def left(c):
    return int(bool(c & LEFT))


def birth(c):
    return int(bool(c & BIRTH))


def flags(c):
    return c & ~HIGH


def high_records(c):
    return 1 if high(c) else None


def right_records(c):
    return 1 if right(c) else None


def left_records(c):
    return 1 if left(c) else None


def higher_flags(c):
    return flags(c) if high(c) else None


def right_when_positive(c):
    return right(c) if high(c) else None


def left_when_right_positive(c):
    return high(c) if right(c) else None


def next_positive(c):
    return int(right(c) or not left(c))


def spills(c):
    return high(c) if not right(c) else None


def received(c):
    return high(c) if birth(c) else None


def positive_transition(c, d):
    return high(d) if high(c) else None


def positive_birth(c, d):
    return 1-high(c) if high(d) else None


def right_transition(c, d):
    return right(d) if high(c) and not right(c) else None


def spontaneous(c, d):
    return 1 if not high(c) and not right(c) and right(d) else None


def invalid_rise(c, d):
    if not birth(d) and high(d) != (right(c) and (high(c) or not left(c))):
        return 1
    return None


def invalid_base(c):
    return 1 if c & ~3 else None


def invalid_level(c):
    return 1 if c & ~15 else None


class Frame(NamedTuple):
    row: tuple
    counts: dict


class Check:
    """Compare filtered words without zipping differently timed grammars."""

    def __init__(self, words):
        self.w = words
        self.cache = {}

    def image(self, x, f, pairs=False):
        if not x:
            return 0
        key = x, f, pairs
        if key in self.cache:
            return self.cache[key]
        w = self.w
        if w.children[x]:
            a, b = w.children[x]
            v = self.image(a, f, pairs)
            if pairs:
                seam = f(w.at(a, w.size[a]-1), w.at(b, 0))
                if seam is not None:
                    v = w.join(v, w.letter(seam))
            v = w.join(v, self.image(b, f, pairs))
        else:
            c = None if pairs else f(w.value[x])
            v = 0 if c is None else w.letter(c)
        self.cache[key] = v
        return v

    def prefix(self, first, offers, ticks):
        """Return the last row and consumed record counts, or None on failure.

        first is the exact dictionary of records on the first requested tick.
        Each offer is a grammar node. Unused suffixes and clocks are ignored.
        """
        if ticks < 1:
            raise ValueError("positive duration required")
        n = len(first)//2
        w, image = self.w, self.image
        full, before, after, counts = {}, {}, {}, {}
        row = [0]*n
        # Counts at level b+1 are the number of high letters at b.
        # Track whether the final tick is retained as well.
        for i in range(n):
            need, final = ticks, True
            for b in range(n+1):
                if not need:
                    break
                key = i, b
                x = offers.get(key, 0)
                if need > w.size[x]:
                    return None
                if key in first and w.at(x, 0) != first[key]:
                    return None
                x = w.slice(x, 0, need)
                if image(x, invalid_level if b else invalid_base):
                    return None
                counts[key] = need
                full[key] = x
                before[key] = w.slice(x, 0, need-final)
                after[key] = w.slice(x, int(key in first), need)
                if b and final:
                    row[i] = b
                final = final and high(w.at(x, need-1))
                need = w.size[image(x, high_records)]
            if need:
                return None

        # First align neighboring supports. Then check updates on
        # active records and pair the transfers between levels.
        for i in range(n):
            base = full[i, 0]
            active = full.get((i, 1), 0)
            if i:
                prev = full[i-1, 0]
                if not w.equal(image(prev, right), image(base, high)):
                    return None
                if not w.equal(image(prev, left_when_right_positive), image(active, left)):
                    return None
            elif image(active, left_records):
                return None
            if i == n-1 and image(base, right_records):
                return None
            if not w.equal(image(base, right_when_positive), image(active, right)):
                return None
            if not w.equal(image(base, positive_birth, True),
                           image(after.get((i, 1), 0), birth)):
                return None

            # Each adjacent pair predicts the right support on a zero,
            # and each site's active records predict its support on a one.
            prior = before.get((i, 1), 0)
            if (image(base, spontaneous, True)
                    or not w.equal(image(base, right_transition, True), image(prior, spills))
                    or not w.equal(image(base, positive_transition, True),
                                   image(prior, next_positive))):
                return None

        if not self.levels(n, first, full, before, after):
            return None
        return Frame(tuple(row), counts)

    def levels(self, n, first, full, before, after):
        """Check pile heights once the support clocks are aligned."""
        w, image = self.w, self.image
        for i in range(n):
            for b in range(1, n+1):
                key = i, b
                x = full.get(key, 0)
                # The b-th level of a newborn pile comes from level b+1
                # of the preceding site, exactly one physical tick earlier.
                sent = image(before.get((i-1, b+1), 0), spills)
                if not w.equal(sent, image(after.get(key, 0), received)):
                    return False
                if not x:
                    continue
                y = full.get((i, b+1), 0)
                if not w.equal(image(x, higher_flags), image(y, flags)):
                    return False
                if image(x, invalid_rise, True):
                    return False
                c = w.at(x, 0)
                if key not in first and not birth(c) and high(c):
                    return False
        return True

    def horizon(self, size, offers):
        return min(self.w.size[offers[i, 0]] for i in range(size))


def agree(check, first, row, offers):
    """Longest valid duration when all first letters have been checked."""
    low = 1
    high_bound = check.horizon(len(row), offers)
    frame = Frame(row, dict.fromkeys(first, 1))
    while low < high_bound:
        mid = (low+high_bound+1)//2
        trial = check.prefix(first, offers, mid)
        if trial is None:
            high_bound = mid-1
        else:
            low, frame = mid, trial
    return low, frame


class Clocks:
    """Discover the first packed return using unequal local clock rates."""

    def __init__(self):
        self.words = Words()
        self.histories = {}
        self.work = Work()

    def discover(self, root):
        self.work = work = Work()
        self.words = w = Words()
        self.histories = histories = {}
        check = self.checker(w)
        x = root
        while True:
            y, first = self.step(x)
            if y == root:
                break
            work.rounds += 1
            trials = {key: c for key, h in histories.items() if (c := h.propose())}
            if all(key in trials and w.at(histories[key].data, trials[key].start) == c
                   for key, c in first.items()):
                offers = {key: w.slice(histories[key].data, c.start, c.start+c.length)
                          for key, c in trials.items()}
                length, frame = agree(check, first, y, offers)
                exhausted = False
                for key, count in frame.counts.items():
                    c = trials[key]
                    histories[key].copy(c.start, count)
                    exhausted |= (count == c.length)
                work.copied += length
                work.longest = max(work.longest, length)
                x = frame.row
                if exhausted:
                    continue
                # A clock has either requested a literal or predicted
                # the wrong symbol for the next physical tick.
                y, first = self.step(x)
                if y == root:
                    break
                work.conflicts += 1
            for key, code in first.items():
                if key not in histories:
                    histories[key] = Predictor(w)
                histories[key].put(code)
            work.literals += 1
            x = y
        return work.copied+work.literals+1


class Levels(Clocks):
    """Record each positive level and a support pair per site."""

    checker = Check
    encode = staticmethod(records)

    def step(self, x):
        y = inverse(x)
        return y, self.encode(x, y)

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        period = self.discover((n,) + (0,)*(n-1))
        last = self.histories.get((n-1, 1))
        epsilon = self.words.size[last.data] % 2 if last else 0
        return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)
