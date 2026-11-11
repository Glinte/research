"""Diagnose the exact window span of an explicitly supplied Catalan set.

The input set is charged, not discovered. Applying this to a canonical
orbit requires a complete reference lap and is not a faster period counter.
Counts are obtained by a rolling mass/overlap DP, without enumerating the
represented hull. A separate search extracts a false-positive certificate.
"""

from collections import Counter, defaultdict
from functools import lru_cache


class HullLimit(Exception):
    def __init__(self, work):
        self.work = dict(work)
        super().__init__('window-hull work cap reached; result incomplete')


def prepare(positives):
    positives = list(positives)
    if not positives or not positives[0]:
        raise ValueError('a nonempty set of nonempty Catalan words is required')
    n = len(positives[0])
    for x in positives:
        mass = 0
        if len(x) != n:
            raise ValueError('equal widths required')
        for i, value in enumerate(x):
            if type(value) is not int or value < 0:
                raise ValueError('nonnegative integer cells required')
            mass += value
            if mass < i+1:
                raise ValueError('Catalan prefixes required')
        if mass != n:
            raise ValueError('mass must equal width')
    # Bytes are just a storage optimization for modest experimental widths.
    convert = bytes if n < 256 else tuple
    positives = [convert(x) for x in positives]
    if len(set(positives)) != len(positives):
        raise ValueError('distinct positive words required')
    return positives


class Hull:
    def __init__(self, positives, window, work_cap=None):
        self.positives = prepare(positives)
        self.width = len(self.positives[0])
        if type(window) is not int or not 1 <= window <= self.width:
            raise ValueError('valid window span required')
        if work_cap is not None and (type(work_cap) is not int or work_cap < 1):
            raise ValueError('positive work cap required')
        self.window, self.work_cap = window, work_cap
        self.work = {'validated_cells': self.width*len(self.positives),
                     'projection_rows': 0, 'transition_trials': 0}
        self.charge('transition_trials', 0)

    def charge(self, category, amount=1):
        self.work[category] += amount
        if self.work_cap is not None and sum(self.work.values()) > self.work_cap:
            raise HullLimit(self.work)

    def rows(self, start):
        self.charge('projection_rows', len(self.positives))
        return {x[start:start+self.window] for x in self.positives}

    def transitions(self, start):
        result = defaultdict(list)
        for row in sorted(self.rows(start)):
            result[row[:-1]].append(row[-1:])
        return result

    def count(self):
        n, w = self.width, self.window
        current = defaultdict(int)
        terminal = 0
        for row in self.rows(0):
            # These are prefixes of supplied Catalan positives.
            current[row[1:], sum(row)] += 1
            if w == n and row[-1] == 1:
                terminal += 1
        peak, nodes = len(current), len(current)
        for start in range(1, n-w+1):
            transitions = self.transitions(start)
            following = defaultdict(int)
            for (tail, mass), multiplicity in current.items():
                for cell in transitions.get(tail, ()):
                    self.charge('transition_trials')
                    total = mass+cell[0]
                    if not start+w <= total <= n:
                        continue
                    if start+w == n and total != n:
                        continue
                    following[(tail+cell)[1:], total] += multiplicity
                    if start+w == n and cell[0] == 1:
                        terminal += multiplicity
            current = following
            peak = max(peak, len(current))
            nodes += len(current)
        return {'states': sum(current.values()), 'terminal_states': terminal,
                'dag_nodes': nodes, 'peak_layer_nodes': peak,
                'work': dict(self.work), 'work_units': sum(self.work.values())}

    def foreign_word(self):
        """Find a hull member outside the positives, or certify none exists.

        Completion counts select a branch with more accepted completions
        than supplied positives. The final gap is therefore a negative.
        This stores the sparse tables; count() alone streams them.
        """
        n, w = self.width, self.window
        transitions = [None]+[self.transitions(i) for i in range(1, n-w+1)]

        @lru_cache(None)
        def completions(position, tail, mass):
            if position == n:
                return int(mass == n)
            total = 0
            for cell in transitions[position-w+1].get(tail, ()):
                self.charge('transition_trials')
                following_mass = mass+cell[0]
                if position+1 <= following_mass <= n:
                    total += completions(position+1, (tail+cell)[1:], following_mass)
            return total

        try:
            positive_counts = Counter(x[:w] for x in self.positives)
            prefix = next((row for row in sorted(self.rows(0))
                           if completions(w, row[1:], sum(row)) > positive_counts[row]), None)
            if prefix is None:
                return None
            compatible = [x for x in self.positives if x[:w] == prefix]
            while len(prefix) < n:
                position, mass = len(prefix), sum(prefix)
                tail = prefix[-(w-1):] if w > 1 else prefix[:0]
                counts = Counter(x[position] for x in compatible)
                for cell in transitions[position-w+1].get(tail, ()):
                    following_mass = mass+cell[0]
                    if not position+1 <= following_mass <= n:
                        continue
                    if completions(position+1, (tail+cell)[1:], following_mass) > counts[cell[0]]:
                        prefix += cell
                        compatible = [x for x in compatible if x[position] == cell[0]]
                        break
                else:
                    raise AssertionError('positive completion gap lost during descent')
            assert not compatible
            return tuple(prefix)
        finally:
            completions.cache_clear()


def minimum_span(positives, work_cap=None):
    """Exact finite diagnostic; a cap raises without claiming a minimum."""
    positives = prepare(positives)
    lo, hi, profiles = 1, len(positives[0]), {}

    def evaluate(w):
        if w not in profiles:
            profiles[w] = Hull(positives, w, work_cap).count()
        return profiles[w]['states']

    while lo < hi:
        middle = (lo+hi)//2
        if evaluate(middle) == len(positives):
            hi = middle
        else:
            lo = middle+1
    assert evaluate(lo) == len(positives)
    witness = None
    if lo > 1:
        assert evaluate(lo-1) > len(positives)
        witness_hull = Hull(positives, lo-1, work_cap)
        witness = witness_hull.foreign_word()
        assert witness is not None
        witness_work = witness_hull.work
    else:
        witness_work = {}
    return {'width': len(positives[0]), 'positive_states': len(positives),
            'minimum_span': lo, 'profiles': profiles, 'witness': witness,
            'witness_work': witness_work,
            'scope': 'exact supplied-set diagnostic; positive-set construction is separate',
            'work_cap_per_call': work_cap}
