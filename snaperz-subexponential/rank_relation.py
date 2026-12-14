"""Verify a pointwise condition on a fixed number of grammar-compressed words."""

from functools import cache
from itertools import chain

from local_history_words import Progression
from rank_disjoint import Scan
from rank_progressions import difference_runs, terms


def _expand(letters, full):
    """Expand every letter indicator in one residue, with one optional default."""
    default = []
    explicit = []
    for c, hits in letters:
        if hits is None:
            default.append(c)
            if len(default) > 1:
                return None
        else:
            explicit.extend((c, 1, interval) for interval in terms(hits))
    if not default:
        return explicit
    d, = default
    return [*explicit, (d, 1, full), *((d, -1, p) for _, _, p in explicit)]


class Relation(Scan):
    """Check all aligned letters using progressions and earlier joint copies."""

    def __init__(self, words, scale, allowed):
        super().__init__(words, scale)
        self.allowed = allowed
        w = words

        @cache
        def positions(node, q):
            if not w.children[node]:
                return {(0, w.value[node]): (0, 0, ())}
            a, b = w.children[node]
            offset = w.size[a]
            data = positions(a, q).copy()
            for (r, c), hits in positions(b, q).items():
                key = (r+offset) % q, c
                data[key] = difference_runs(data.get(key, ()), hits, offset, scale)
            return data

        self.positions = positions

    def _trial(self, words, q, n):
        def count(sums, tags, interval):
            if len(tags) == len(sums):
                return 0 if self.allowed(*tags) else interval.count_terms()
            total = 0
            for c, sign, p in sums[len(tags)]:
                common = interval.intersect(p)
                if common is not None:
                    total += sign*count(sums, (*tags, c), common)
            return total

        classes = {}
        for j, node in enumerate(words):
            for (r, c), hits in self.positions(node, q).items():
                if r not in classes:
                    classes[r] = [[] for _ in words]
                classes[r][j].append((c, hits))
        for r, group in classes.items():
            full = Progression(r, r+q*((n-1-r)//q), q)
            sums = [_expand(letters, full) for letters in group]
            if any(part is None for part in sums):
                return None
            if count(sums, (), full):
                return False
        return True

    def arithmetic(self, *words):
        w = self.w
        n = w.size[words[0]]
        if n <= 64:
            return all(self.allowed(*(w.at(x, i) for x in words)) for i in range(n))
        for q in chain((self.scale,), range(1, self.scale)):
            ok = self._trial(words, q, n)
            if ok is not None:
                return ok
        return None
