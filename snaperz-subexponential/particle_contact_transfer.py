"""Exact fixed-period erodible counting with at most binom(2p,p) frontiers.

Each frontier is a contact-normalized temporal particle-height walk and
its next-join requirements. Rotation is a weighted quotient: distinct
raw next profiles contribute separately even if their orbits coincide.
No counting result is returned from an incomplete graph.
"""

from collections import Counter
from dataclasses import dataclass

from controlled_peak import velocity
from periodic_contact_transfer import ContactGraph
from root_terminal_observation import least_rotation


class ParticleLimit(Exception):
    pass


class Ledger:
    def __init__(self, maximum):
        self.maximum = maximum
        self.work = Counter()

    def charge(self, name, amount=1):
        if self.work['selected_work'] + amount > self.maximum:
            raise ParticleLimit
        self.work[name] += amount
        self.work['selected_work'] += amount


def normalize(frontier):
    """Return the least simultaneous time rotation and its offset."""
    h, req = frontier
    word, shift = least_rotation(tuple(zip(h, req)))
    return (tuple(a for a, _ in word), tuple(b for _, b in word)), shift


def next_profiles(frontier, ledger):
    """Yield each distinct raw next profile once, with exact requirements.

    A time-step has at most two possible successors. Joining choices that
    produce the same velocity merge to one unrestricted requirement;
    they are not two different physical states.
    """
    h, req = frontier
    p = len(h)
    bounds = [range(a + 1, a + 2) if q == 1 else range(1, a + 1 + (q == -1))
              for a, q in zip(h, req)]
    tables = []
    for t in range(p):
        table = {}
        incoming = h[t] - h[(t + 1) % p]
        for a in bounds[t]:
            choices = {}
            for joined in (False, True):
                ledger.charge('local_rule_evaluations')
                try:
                    outgoing = velocity(1 + h[t] - a, incoming, joined)
                except ValueError:
                    continue
                b = a - outgoing
                if b in bounds[(t + 1) % p]:
                    choices[b] = choices.get(b, 0) | (1 << joined)
            table[a] = tuple((b, -1 if mask == 3 else 0 if mask == 1 else 1)
                             for b, mask in choices.items())
        tables.append(table)
    for first in bounds[0]:
        pending = [((first,), (), first == 1)]
        while pending:
            values, requirements, contact = pending.pop()
            ledger.charge('temporal_walk_nodes')
            t = len(values) - 1
            for b, q in tables[t][values[-1]]:
                if t == p - 1:
                    if b == first and contact:
                        ledger.charge('yielded_profile_coordinates', p)
                        yield values, requirements + (q,)
                else:
                    pending.append((values + (b,), requirements + (q,), contact or b == 1))


@dataclass
class ParticleGraph:
    period: int
    rotation_quotient: bool
    frontiers: tuple
    rows: tuple
    accepting: frozenset
    work: dict

    def _with_empty_source(self):
        # The particle root is width one. Add a dummy width-zero vertex
        # solely to use the already-tested generic weighted graph routines.
        return ContactGraph(self.period, self.rotation_quotient,
                            (None,) + self.frontiers,
                            (((1, 1),),) + tuple(tuple((j + 1, m) for j, m in row)
                                                for row in self.rows),
                            frozenset(j + 1 for j in self.accepting), self.work)

    def counts(self, max_width):
        return self._with_empty_source().counts(max_width)

    def all_width_summary(self):
        result = self._with_empty_source().all_width_summary()
        result['representation'] = 'particle_height_and_join_requirement'
        result['frontiers'] = len(self.frontiers)
        result['transitions'] = sum(map(len, self.rows))
        # Exclude the dummy source from successful-frontier accounting.
        result['successful_frontiers'] -= 1
        return result


def particle_graph(period, rotation_quotient=True, max_frontiers=100000,
                   max_profiles=3000000, max_work=100000000):
    """Complete the reachable graph, or return an explicit budget record.

    max_work bounds the selected operation ledger, not wall time or all
    Python/bit operations. The finite O(poly(p)*8^p) construction bound
    is separate. Failed probes are charged; incomplete graphs expose no
    counts, acyclicity, or infinite-support classification.
    """
    if type(period) is not int or period < 1:
        raise ValueError('positive integer period required')
    if type(rotation_quotient) is not bool:
        raise ValueError('Boolean rotation flag required')
    if any(type(cap) is not int or cap < 1
           for cap in (max_frontiers, max_profiles, max_work)):
        raise ValueError('positive integer budgets required')
    root = ((1,) * period, (-1,) * period)
    frontiers, indices, rows, accepting = [root], {root: 0}, [], set()
    ledger, candidates = Ledger(max_work), 0

    def limited(reason):
        return dict(status=reason, period_divisor=period,
                    rotation_quotient=rotation_quotient,
                    stored_frontiers=len(frontiers), completed_rows=len(rows),
                    candidate_profiles=candidates, max_frontiers=max_frontiers,
                    max_profiles=max_profiles, max_work=max_work,
                    work=dict(ledger.work))

    while len(rows) < len(frontiers):
        frontier, row = frontiers[len(rows)], Counter()
        if 1 not in frontier[1]:
            accepting.add(len(rows))
        try:
            for target in next_profiles(frontier, ledger):
                if candidates == max_profiles:
                    return limited('profile_budget')
                candidates += 1
                if rotation_quotient:
                    ledger.charge('rotation_profile_coordinates', period)
                    target, _ = normalize(target)
                if target not in indices:
                    if len(frontiers) == max_frontiers:
                        return limited('frontier_budget')
                    indices[target] = len(frontiers)
                    frontiers.append(target)
                row[indices[target]] += 1
        except ParticleLimit:
            return limited('work_budget')
        rows.append(tuple(sorted(row.items())))
    return ParticleGraph(period, rotation_quotient, tuple(frontiers), tuple(rows),
                         frozenset(accepting), dict(ledger.work))
