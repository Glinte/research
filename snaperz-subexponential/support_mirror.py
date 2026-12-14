"""Verify separate support grammars by matching the two directions of time."""

from crossing_duality import retiming_word
from local_history import Predictor, Work, discover, inverse
from local_history_words import Words


def codes(x):
    """Low bits S,U, then L only at an occupied site."""
    s = tuple(int(a > 0) for a in x) + (0,)
    return tuple(s[i] + 2*s[i+1] + 4*s[i]*s[i-1] for i in range(len(x)))


def _own(c, d):
    return c & 1


def _right(c, d):
    return (c >> 1) & 1


def _left_active(c, d):
    return c >> 2 if c & 1 else None


def _right_active(c, d):
    return c & 1 if c & 2 else None


def _extra(c, d):
    # U among 01 events on the edge to our left.
    return _right(c, d) if c & 5 == 1 else None


def _ordinary(c, d):
    if d is None or c & 3 == 3:
        return None
    return (c & 3) + 4*(c & 3 == 1 and bool(d & 2))


def _reflected(c, d):
    if c & 3 == 3:
        return None
    return (c & 3) + 4*(c & 3 == 1 and d is not None and d & 3 == 3)


def _bad_input(c, d):
    if d is None:
        return None
    if c & 1 and bool(d & 1) != (bool(c & 2) or not c & 4):
        return 1
    if c & 3 == 0 and d & 2:
        return 1


def _bad_output(c, d):
    if d is None:
        return None
    if not c & 1 and d & 3 == 3:
        return 1
    if d & 5 == 5 and bool(d & 2) != (c & 5 == 5):
        return 1


def _bad_letter(c, d):
    return 1 if c not in (0, 1, 2, 3, 5, 7) else None


def _bad_head(c, d):
    return 1 if c & 5 != 1 else None


def _bad_end(c, d):
    return 1 if c & 2 else None


class MirrorWords(Words):
    def __init__(self):
        super().__init__()
        self.images = {}
        self.runs = {0: (0, 0, 0)}

    def project(self, word, rule, after=None):
        """Erase or relabel each symbol, optionally reading its successor."""
        if not word:
            return 0
        key = word, rule, after
        if key not in self.images:
            if self.children[word]:
                a, b = self.children[word]
                result = self.join(self.project(a, rule, self.at(b, 0)),
                                   self.project(b, rule, after))
            else:
                letter = rule(self.value[word], after)
                result = 0 if letter is None else self.letter(letter)
            self.images[key] = result
        return self.images[key]

    def support_runs(self, word):
        """Lengths of the prefix, suffix and longest run of right support."""
        if word not in self.runs:
            if self.children[word]:
                a, b = self.children[word]
                p, q, r = self.support_runs(a)
                u, v, w = self.support_runs(b)
                self.runs[word] = (p+u if p == self.size[a] else p,
                                   v+q if v == self.size[b] else v, max(r, w, q+u))
            else:
                self.runs[word] = (int(bool(self.value[word] & 2)),)*3
        return self.runs[word]

    def prefix(self, x, y):
        return self.size[x] <= self.size[y] and self.equal(x, self.slice(y, 0, self.size[x]))

    def consumed(self, word, count):
        """Number of letters before the next unconsumed reflected event."""
        used = 0
        while self.children[word]:
            a, b = self.children[word]
            events = self.size[self.project(a, _reflected)]
            if count < events:
                word = a
            else:
                word = b
                count -= events
                used += self.size[a]
        return used + int(bool(word) and (count > 0 or self.value[word] & 3 == 3))

    def consistent(self, words, check):
        p = self.project
        if p(words[0], _bad_head) or p(words[-1], _bad_end):
            return False
        if any(p(word, _bad_letter) or p(word, check) for word in words):
            return False
        return all(self.equal(p(a, _right), p(b, _own)) and
                   self.equal(p(a, _right_active), p(b, _left_active))
                   for a, b in zip(words, words[1:]))

    def verify(self, x, normal, mirror):
        """Read both proposals on [0,T], including x and D x. Return X(T) or None."""
        n = len(x)
        if len(normal) != n or len(mirror) != n:
            return None
        t = self.size[normal[0]]-1
        if t < 0 or any(self.size[w] != t+1 for w in (*normal, *mirror)):
            return None
        dual = retiming_word(x)
        for streams, row in ((normal, x), (mirror, dual)):
            if tuple(self.at(w, 0) for w in streams) != codes(row):
                return None
        # Known reflected columns at negative times.
        early = [[] for _ in x]
        for _ in range(n-1):
            dual = inverse(dual)
            for col, code in zip(early, codes(dual)):
                col.append(code)
        wide = [self.join(self.build(reversed(col)), w) for col, w in zip(early, mirror)]
        if not self.consistent(normal, _bad_input) or not self.consistent(wide, _bad_output):
            return None

        h, prev, end = 0, t, []
        for pile, a, b in zip(x, normal, wide):
            # At 01 on the preceding edge the third bit must agree.
            if not self.prefix(self.project(self.slice(a, 0, t), _extra),
                               self.project(self.slice(b, n-h, n+t), _extra)):
                return None
            h += pile
            out = self.slice(b, n-h, n+t)
            events = self.project(a, _ordinary)
            if not self.prefix(events, self.project(out, _reflected)):
                return None
            z = self.consumed(out, self.size[events]) - h
            if z > prev:
                return None
            end.append(prev-z)
            prev = z
        if prev != t-n:
            return None

        # Every reflected edge has been checked through t-n. Read its short tail.
        dual = retiming_word(end)
        for a in range(t, max(-1, t-n), -1):
            if tuple(self.at(w, a) for w in mirror) != codes(dual):
                return None
            dual = inverse(dual)
        return tuple(end)


class Support(Predictor):
    @property
    def own(self):
        # The low bit is the site's support, as required by discover().
        return self.data


class Mirror:
    def put(self, row):
        for h, c in zip(self.histories, codes(row) + codes(retiming_word(row))):
            h.put(c)

    def agree(self, starts, length, first):
        """Longest correct proposal prefix before the first packed return."""
        n, w = len(first), self.words
        lo, hi = 0, length
        while lo < hi:
            k = (lo+hi+1)//2
            streams = [w.slice(h.data, starts[i], starts[i]+k)
                       for i, h in enumerate(self.histories)]
            prefix, _, longest = w.support_runs(w.slice(streams[0], 0, k-1))
            endpoint = None
            if first[0]+prefix < n and longest < n-1:
                endpoint = w.verify(first, streams[:n], streams[n:])
            if endpoint is None:
                hi = k-1
            else:
                self.last = endpoint
                lo = k
        return lo

    def at(self, starts, index):
        return self.last

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.work = Work()
        self.words = MirrorWords()
        hs = self.histories = [Support(self.words) for _ in range(2*n)]
        return discover(n, self, dict(enumerate(hs)), hs[0], hs[n-1], self.work)
