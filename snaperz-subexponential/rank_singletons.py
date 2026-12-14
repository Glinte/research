"""Check one pair of bits per selected drop at even width."""

from typing import NamedTuple

from idle_history import _check
from rank_disjoint import Disjoint
from rank_positive import Positive, _scan
from rank_positive import Verify as PositiveVerify
from rank_positive import step as positive_step


def step(tails):
    after, records = positive_step(tails)
    for i in range(len(tails)):
        s, nxt, a, p, u, v = records[i, 0]
        records[i, 0] = (s, nxt, a, p, (1-u)*v)
        p, a, u_in, v = records[i, 1]
        records[i, 1] = (p, a, s*(u+u_in), (1-u_in)*v)
    return after, records


class _Outside(NamedTuple):
    ordinary: int
    singleton: int
    silent: int


class _Inside(NamedTuple):
    ordinary: int
    selected: int
    carry: int


class Verify(PositiveVerify):
    rises_only = True

    def __init__(self, words, n):
        super().__init__(words, n)
        self.scan = Disjoint(words, 1)

        @_scan(words, _Outside)
        def outside(letter, state):
            # -1 during an episode, 2 after a selected drop, otherwise
            # the preceding ordinary transfer bit (zero at the root).
            prior, gap = state
            s, nxt, _, p, rise = letter
            flag = silent = None
            if s:
                if prior == 2:
                    flag = int(not nxt)
                elif prior != -1 and not p:
                    _check(nxt == prior)
                prior = -1 if nxt else 2 if p else rise
            # A second test keeps only nonempty groups of singletons
            # that send nothing. A continuing ordinary run spoils a gap.
            if p:
                if gap is not None:
                    silent = int(gap == 1)
                gap = None if nxt else 0
            elif s and gap is not None:
                gap = -1 if gap < 0 or nxt or rise else 1
            return (prior, gap), _Outside(s*(1-p)*nxt, flag, silent)

        @_scan(words, _Inside)
        def inside(letter, state):
            pending, need = state
            p, a, c, rise = letter
            _check(c in (0, 1) and (not need or p*c))
            drop = p*a*(1-c)
            flag = None
            if p:
                flag, pending = pending, None
                if drop:
                    pending = rise
            elif c and pending is not None:
                # A visible ordinary episode ends the possible carry.
                pending = 0
            return (pending, rise and not drop), _Inside((1-p)*c, (p, a, p*c, rise), flag)

        self.outside, self.inside = outside, inside

    def refine(self):
        self.scan = Disjoint(self.w, 2*self.scan.scale)

    def tick_records(self, x, y):
        w = self.w
        (prior, gap), left = self.outside(x, (0, None))
        (pending, _), right = self.inside(y, (None, False))
        self.same(left.ordinary, right.ordinary)
        f, r = left.singleton, right.carry
        # The last gap may end before the following birth, or between
        # that birth and the next selected run. Close it provisionally.
        if prior == 2:
            f = w.join(f, w.letter(0))
        if pending is not None:
            r = w.join(r, w.letter(pending))
        b = left.silent
        if gap is not None:
            b = w.join(b, w.letter(int(gap == 1)))
        certified = self.scan.certify(b, r)
        if certified is None:
            certified = self.scan.certify(f, r)
        _check(certified)
        return x, right.selected

    def supports(self, x, y, right, zeros):
        # The shared checks give C <= S*U. The two gap scans in
        # tick_records rule out the first missing collision.
        pass


class Singletons(Positive):
    verifier = Verify
    advance = staticmethod(step)
