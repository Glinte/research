"""Ordinary/physical sweep surgery and exact returns to the changed arrows.

The reference constructor explicitly builds a smaller base cycle. Its
work is charged; this is not a fast oracle for an unspecified history.
"""

from __future__ import annotations
from dataclasses import dataclass

from snaperz import sweep
from payload_records import WalkSummary


def charge(work,key,amount=1):
    if work is not None:
        work[key] = work.get(key,0)+amount


def catalan_tuple(state):
    a = tuple(state)
    surplus = 0
    if not a or any(type(x) is not int or x < 0 for x in a):
        raise ValueError('a nonempty Catalan state is required')
    for x in a:
        surplus += x-1
        if surplus < 0:
            raise ValueError('a Catalan prefix has negative surplus')
    if surplus:
        raise ValueError('mass must equal width')
    return a


def rightmost(a):
    return max(i for i,x in enumerate(a) if x)


def split_retraction(state):
    a = list(catalan_tuple(state))
    s = rightmost(a)
    if s > 0 and a[s] == 1 and a[s-1] >= 2:
        assert s+1 < len(a)
        a[s-1] -= 1
        a[s+1] += 1
    return tuple(a)


def split_pair(lower):
    z = catalan_tuple(lower)
    r = rightmost(z)
    bad,good = list(z)+[0,0],list(z)+[0,0]
    bad[r] += 1
    bad[r+1] += 1
    good[r+1] += 1
    good[r+2] += 1
    return tuple(bad),tuple(good)


def split_label(bad):
    a = list(catalan_tuple(bad))
    s = rightmost(a)
    if s == 0 or a[s] != 1 or a[s-1] < 2:
        raise ValueError('the state is not a changed retraction input')
    a[s] -= 1
    a[s-1] -= 1
    assert a[-2:] == [0,0]
    return catalan_tuple(a[:-2])


def inverse_sweep(state):
    a = list(state)
    for i in range(len(a)-2,-1,-1):
        if a[i] == 0:
            continue
        if a[i+1] == 0:
            a[i],a[i+1] = 1,a[i]-1
        else:
            a[i] += 1
            a[i+1] -= 1
    return tuple(a)


@dataclass(frozen=True,slots=True)
class GuardedSummary:
    walk: WalkSummary = WalkSummary()
    survivors: tuple[tuple[int,int],...] = ((0,0),(1,1))

    @staticmethod
    def step(delta):
        walk = WalkSummary.step(delta)
        pairs = ((0,-1),(1,1)) if delta == -1 else ((0,1),(1,0)) if delta == 0 else ((1,2),(2,1))
        return GuardedSummary(walk,pairs)

    def _at(self,j):
        if j > self.walk.maximum+1:
            return j
        for key,value in self.survivors:
            if j == key:
                return value
        return None

    def then(self,other,work=None):
        charge(work,'guard_compositions')
        walk = self.walk.then(other.walk,work)
        shift = self.walk.drift
        candidates = {j for j,_ in self.survivors} | {shift+j for j,_ in other.survivors}
        pairs = []
        for j in sorted(candidates):
            if not 0 <= j <= walk.maximum+1:
                continue
            k = self._at(j)
            if k is None:
                continue
            image = other._at(k-shift)
            if image is not None:
                pairs.append((j,shift+image))
        assert len(pairs) <= 2
        assert len({v for _,v in pairs}) == len(pairs)
        assert all(walk._at(j) == v for j,v in pairs)
        return GuardedSummary(walk,tuple(pairs))


@dataclass(frozen=True,slots=True)
class History:
    guard: GuardedSummary = GuardedSummary()
    left: History | None = None
    right: History | None = None

    @staticmethod
    def step(delta,work=None):
        charge(work,'history_leaves')
        return History(GuardedSummary.step(delta))

    def then(self,other,work=None):
        if self.guard.walk.length == 0:
            return other
        if other.guard.walk.length == 0:
            return self
        charge(work,'history_joins')
        return History(self.guard.then(other.guard,work),self,other)

    def repeated(self,count,work=None):
        if type(count) is not int or count < 0:
            raise ValueError('a nonnegative integer repetition count is required')
        answer,power = History(),self
        while count:
            if count & 1:
                answer = answer.then(power,work)
            count //= 2
            if count:
                power = power.then(power,work)
        return answer

    def interval(self,begin,end,work=None):
        length = self.guard.walk.length
        if type(begin) is not int or type(end) is not int or not 0 <= begin <= end <= length:
            raise ValueError('an interval inside the supplied history is required')
        charge(work,'history_interval_queries')
        if begin == end:
            return History()
        if begin == 0 and end == length:
            return self
        assert self.left is not None and self.right is not None
        split = self.left.guard.walk.length
        if end <= split:
            return self.left.interval(begin,end,work)
        if begin >= split:
            return self.right.interval(begin-split,end-split,work)
        return self.left.interval(begin,split,work).then(self.right.interval(0,end-split,work),work)

    def safe_prefix(self,position,start,width,work=None):
        """Summarize steps before the first ordinary/physical disagreement.

        Returns the whole supplied walk if it has no disagreement. The
        supplied walk's actual blockless realization is a separate premise.
        """
        self.guard.walk.payload_at(position,start,width)
        node,answer,j,r = self,WalkSummary(),position,start
        while True:
            charge(work,'guard_queries')
            if node.guard._at(j-r) is not None:
                return answer.then(node.guard.walk,work)
            if node.guard.walk.length == 1:
                assert node.guard.walk.drift == 1 and j == r
                return answer
            left = node.left
            assert left is not None and node.right is not None
            image = left.guard._at(j-r)
            charge(work,'guard_queries')
            if image is None:
                node = left
            else:
                answer = answer.then(left.guard.walk,work)
                j = r+image
                r += left.guard.walk.drift
                node = node.right


def history(increments,work=None):
    nodes = [History.step(d,work) for d in increments]
    while len(nodes) > 1:
        nodes = [nodes[i].then(nodes[i+1],work) if i+1 < len(nodes) else nodes[i]
                 for i in range(0,len(nodes),2)]
    return nodes[0] if nodes else History()


class CycleCache:
    """Explicit full base cycles, with shared balanced height programs."""

    def __init__(self):
        self.owners = {}
        self.cycles = []

    def lookup(self,base,work=None,base_limit=None):
        if base not in self.owners:
            charge(work,'base_cache_misses')
            orbit,heights,x = [],[],base
            n = len(base)
            while True:
                orbit.append(x)
                heights.append(rightmost(x))
                charge(work,'base_position_coordinate_budget',n)
                x = sweep(x)
                charge(work,'base_sweeps')
                charge(work,'base_gates',n-1)
                if x == base:
                    break
                if base_limit is not None and len(orbit) >= base_limit:
                    raise RuntimeError('explicit base-cycle construction reached its sweep limit')
            differences = [b-a for a,b in zip(heights,heights[1:]+heights[:1])]
            lap = history(differences,work)
            index = len(self.cycles)
            self.cycles.append((orbit,lap))
            for phase,x in enumerate(orbit):
                self.owners[x] = (index,phase)
            charge(work,'base_owner_entries',len(orbit))
            charge(work,'base_cycles_built')
        else:
            charge(work,'base_cache_hits')
        index,phase = self.owners[base]
        orbit,lap = self.cycles[index]
        rotated = lap.interval(phase,len(orbit),work).then(lap.interval(0,phase,work),work)
        return orbit,phase,rotated


def construct_return(lower,work=None,base_limit=None,cache=None):
    """Exact weighted section return for A_(m+2), labelled by lower in C_m.

    Reference construction traverses one A_(m+1) cycle in full. No
    subexponential complexity claim is made for it or repeated calls.
    """
    z = catalan_tuple(lower)
    if base_limit is not None and (type(base_limit) is not int or base_limit < 1):
        raise ValueError('a positive base sweep limit is required')
    bad,_ = split_pair(z)
    source = inverse_sweep(bad)
    charge(work,'ordinary_inverse_gates',len(source)-1)
    n,r = len(z)+1,rightmost(z)
    base = list(z)+[0]
    base[r] += 1
    base = tuple(base)
    if cache is None:
        cache = CycleCache()
    orbit,phase,lap = cache.lookup(base,work,base_limit)
    triple = lap.repeated(3,work)
    prefix = triple.safe_prefix(r+1,r,n,work)
    assert prefix.length < 3*len(orbit), 'a physical leaf must reach a changed source'
    endpoint = list(orbit[(phase+prefix.length) % len(orbit)])+[0]
    payload = prefix.payload_at(r+1,r,n)
    endpoint[payload] += 1
    endpoint = tuple(endpoint)
    ordinary_image = sweep(endpoint)
    charge(work,'ordinary_readout_gates',n)
    target = split_label(ordinary_image)
    assert split_retraction(ordinary_image) != ordinary_image
    visits = source[-1]+prefix.physical_terminal_visits(r+1,r,n)
    return dict(source=source,target=target,endpoint=endpoint,
                clock=1+prefix.length,terminal_visits=visits,
                base_period=len(orbit),safe_steps=prefix.length)
