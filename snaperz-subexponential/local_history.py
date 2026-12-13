"""Discover and validate blocks of the inverse Snaperz sweep from local histories."""

from dataclasses import dataclass
from typing import NamedTuple

from local_history_words import Words


def inverse(x):
    support = tuple(int(a > 0) for a in x) + (0,)
    flux = tuple(a * (1-support[i+1]) - support[i] for i, a in enumerate(x)) + (0,)
    return tuple(a + flux[i-1] - flux[i] for i, a in enumerate(x))


def messages(x):
    return tuple(2*a + (b > 0) for a, b in zip(x, x[1:] + (0,)))


class Copy(NamedTuple):
    start: int
    length: int


class Predictor:
    """Keep earlier phrase ends. Search the nearby occurrences of this phrase."""

    def __init__(self, words):
        self.words = words
        self.data = 0
        self.anchor = []
        self.base = 0
        self.stage = self.window = 0

    def put(self, code):
        w = self.words
        self.data = w.join(self.data, w.letter(code))

    def copy(self, start, length):
        w = self.words
        self.data = w.join(self.data, w.slice(self.data, start, start+length))

    def propose(self):
        """Return a median past source, or begin a phrase with a literal."""
        w = self.words
        end = w.size[self.data]
        length = end - self.base
        if not length:
            return None
        m = 1 << (length.bit_length()-1)
        if m != self.stage:
            self.stage, self.window = m, 0
        pat = w.slice(self.data, self.base, end)
        while self.window < 2*len(self.anchor):
            # Two intervals cover all starts of length <= 2m copies
            # containing this anchor. Keep the order fixed within a stage.
            i, half = divmod(self.window, 2)
            right = self.anchor[i] - half*m
            lo = max(0, right-m+1)
            hi = min(right, self.base-length-1)
            if lo <= hi:
                matches = w.near(pat, self.data, lo, hi)
                if matches is not None:
                    pos = matches.median() + length
                    return Copy(pos, min(2*m-length, self.base-pos))
            self.window += 1
        # Either the final symbol was new in this context or every
        # earlier match already reached the end of the source prefix.
        self.anchor.append(end-1)
        self.base, self.stage, self.window = end, 0, 0
        return None


class History(Predictor):
    """Add the three letter maps used by the simultaneous site counter."""

    def __init__(self, words):
        super().__init__(words)
        self.own = self.right = self.flow = 0

    def put(self, code):
        w = self.words
        x, r = divmod(code, 2)
        s = int(x > 0)
        super().put(code)
        self.own = w.join(self.own, w.letter(s))
        self.right = w.join(self.right, w.letter(r))
        self.flow = w.join(self.flow, w.letter(x*(1-r)-s))

    def copy(self, start, length):
        w = self.words

        def append(word):
            return w.join(word, w.slice(word, start, start+length))

        super().copy(start, length)
        self.own = append(self.own)
        self.right = append(self.right)
        self.flow = append(self.flow)


def agree(histories, starts, length, first):
    """Maximal true prefix of the proposed copies, capped at length."""
    w = histories[0].words
    if any(w.at(h.data, starts[i]) != c for i, (h, c) in enumerate(zip(histories, messages(first)))):
        return 0
    good = length
    for i, left in enumerate(histories[:-1]):
        a, b = starts[i], starts[i+1]
        # The right support predicted at one site must be its neighbor's own.
        good = w.common(left.right, a, histories[i+1].own, b, good)
        if good <= 1:
            return good
        # The right history was previously driven by the left site's
        # flow at b. The prospective new driver reads it at a instead.
        good = w.common(left.flow, a, left.flow, b, good-1) + 1
    return good


@dataclass
class Work:
    rounds: int = 0
    literals: int = 0
    copied: int = 0
    longest: int = 0
    conflicts: int = 0


def extend(initial, table, histories, work, ticks):
    """Continue for a fixed duration, or stop before a packed return."""
    x = initial
    while ticks is None or ticks > 0:
        first = inverse(x)
        if ticks is None and first == initial:
            break
        work.rounds += 1
        trials = {key: h.propose() for key, h in histories.items()}
        if all(trials.values()):
            length = min(c.length for c in trials.values())
            if ticks is not None:
                length = min(length, ticks)
            starts = {key: c.start for key, c in trials.items()}
            good = table.agree(starts, length, first)
            if good:
                if ticks is not None:
                    ticks -= good
                x = table.at(starts, good-1)
                for key, h in histories.items():
                    h.copy(starts[key], good)
                work.copied += good
                work.longest = max(work.longest, good)
                if good == length:
                    continue
                first = inverse(x)
                if ticks is None and first == initial:
                    break
            work.conflicts += 1
        if ticks is not None:
            ticks -= 1
        table.put(first)
        work.literals += 1
        x = first
    return x


def discover(n, table, histories, head, terminal, work):
    """Run one predictor per synchronized stream and count the packed lap."""
    # Accepted copies exclude the packed root. Only a literal tick can
    # end the lap when extending without a fixed duration.
    extend((n,) + (0,)*(n-1), table, histories, work, None)
    w = head.words
    period = w.size[head.data]+1
    # The terminal is Boolean. Compute parity by evaluating its grammar.
    parity = [0]
    for j in range(1, len(w.size)):
        if w.children[j]:
            a, b = w.children[j]
            parity.append(parity[a] ^ parity[b])
        else:
            parity.append(w.value[j] & 1)
    epsilon = parity[terminal.own]
    return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)


class Local:
    def __init__(self):
        self.words = Words()
        self.histories = []
        self.work = Work()

    def put(self, row):
        for h, code in zip(self.histories, messages(row)):
            h.put(code)

    def at(self, starts, index):
        return tuple(self.words.at(h.data, starts[i]+index)//2
                     for i, h in enumerate(self.histories))

    def agree(self, starts, length, first):
        return agree(self.histories, starts, length, first)

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.work = Work()
        self.words = Words()
        self.histories = hs = [History(self.words) for _ in range(n)]
        return discover(n, self, dict(enumerate(hs)), hs[0], hs[-1], self.work)
