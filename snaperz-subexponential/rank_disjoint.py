"""Check compressed streams, remembering only hard first occurrences."""

from functools import cache
from itertools import chain

from local_history_words import Progression
from rank_progressions import difference_runs, terms


class Scan:
    """Return True only for a certified pointwise relation. None exhausts a budget."""

    def __init__(self, words, scale):
        if type(scale) is not int or scale < 1:
            raise ValueError("positive integral scale required")
        self.w = words
        self.scale = scale
        self.splits = self.copies = self.direct = 0

    def _earlier(self, words, pieces, ends, k):
        """Find the start of an earlier joint occurrence crossing a leaf end."""
        w = self.w
        for end in reversed(ends):
            lo = max(0, end-k+1)
            hits = Progression(lo, end-1)
            for x, a in zip(words, pieces):
                match = w.near(a, x, lo, end-1)
                if match is None or (hits := hits.intersect(match)) is None:
                    break
            else:
                return hits.first
        return None

    def _copy_matches(self, words, pieces, source, k):
        # By default _earlier has matched every operand.
        return True

    def certify(self, *words):
        """A split costs one unit at its scale, with a fresh budget per call."""
        w = self.w
        n = w.size[words[0]]
        if any(n != w.size[x] for x in words):
            return False
        if not n:
            return True
        # The whole interval can be easy even if its length isn't dyadic.
        answer = self.arithmetic(*words)
        if answer is not None:
            self.direct += 1
            return answer
        ends = []
        charged = {}
        stack = [(0, 1 << (n-1).bit_length())]
        while stack:
            t, k = stack.pop()
            if t >= n:
                continue
            if t+k <= n:
                pieces = tuple(w.slice(x, t, t+k) for x in words)
                answer = self.arithmetic(*pieces)
                if answer is False:
                    return False
                if answer:
                    self.direct += 1
                    ends.append(t+k)
                    continue
                source = self._earlier(words, pieces, ends, k)
                if source is not None:
                    if not self._copy_matches(words, pieces, source, k):
                        return False
                    self.copies += 1
                    ends.append(t+k)
                    continue
                charged[k] = charged.get(k, 0)+1
                if charged[k] > 1+2*self.scale:
                    return None
                self.splits += 1
            # At length one the direct test always decides.
            stack.append((t+k//2, k//2))
            stack.append((t, k//2))
        return True


class Disjoint(Scan):
    """Certify disjoint supports on a pair of compressed bit streams."""

    def __init__(self, words, scale):
        super().__init__(words, scale)
        w = words

        @cache
        def positions(node, modulus, phase):
            if not w.children[node]:
                return {phase: (0, 0, ())} if w.value[node] else {}
            a, b = w.children[node]
            offset = w.size[a]
            data = positions(a, modulus, phase).copy()
            for r, hits in positions(b, modulus, (phase+offset) % modulus).items():
                data[r] = difference_runs(data.get(r, ()), hits, offset, scale)
            return data

        self.positions = positions

    def _residue(self, a, b, x, y):
        """Both hit sets are nonempty. None denotes too many changes of spacing."""
        if a is not None and b is not None:
            return all(p.intersect(q) is None for p in terms(a) for q in terms(b))
        if a is None:
            a, y = b, x
        if a is None or sum(count for _, count in a[2]) >= self.scale:
            return None
        return not any(self.w.at(y, t) for p in terms(a)
                       for t in range(p.first, p.last+1, p.step))

    def arithmetic(self, x, y):
        """For each residue, try exact progressions or a few individual probes."""
        for q in chain((self.scale,), range(1, self.scale)):
            a, b = self.positions(x, q, 0), self.positions(y, q, 0)
            for residue in a.keys() & b.keys():
                ok = self._residue(a[residue], b[residue], x, y)
                if ok is None:
                    break
                if not ok:
                    return False
            else:
                return True
        return None
