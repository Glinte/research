"""Exact finite survival analysis for supplied window-filter domains.

This enumerates the represented domain and charges that enumeration. It
is a diagnostic for the temporal representation hypothesis, not a cheap
constructor for canonical allowed-value tables.
"""

from collections import Counter, deque

from snaperz import sweep
from window_support_closure import coordinate_domains, validate_tables


class DomainLimit(Exception):
    def __init__(self, nodes, states):
        self.nodes, self.states = nodes, states
        super().__init__('window-domain enumeration exceeded its node cap')


def enumerate_window_domain(width, window, tables, node_cap=5000000):
    validate_tables(width, window, tables)
    if type(node_cap) is not int or node_cap < 1:
        raise ValueError('positive integer node cap required')
    domains = coordinate_domains(width, window, tables)
    accepted, nodes = [], 0

    def visit(prefix, mass):
        nonlocal nodes
        nodes += 1
        if nodes > node_cap:
            raise DomainLimit(nodes, len(accepted))
        i = len(prefix)
        if i == width:
            if mass == width:
                accepted.append(prefix)
            return
        for value in domains[i]:
            if not i+1 <= mass+value <= width:
                continue
            word = prefix+(value,)
            if i+1 >= window and word[-window:] not in tables[i+1-window]:
                continue
            visit(word, mass+value)

    visit((), 0)
    return {'states': accepted, 'search_nodes': nodes}


def survival_kernel(domain, step=sweep):
    """Find complete cycles and first-exit times inside an explicit set.

    The step must be injective on the supplied domain. A state's escape
    time is the first positive t with step^t(x) outside the domain.
    Remaining states lie on complete cycles and never escape.
    """
    domain = list(domain)
    members = set(domain)
    if len(members) != len(domain):
        raise ValueError('distinct domain states required')
    successor = {x: step(x) for x in domain}
    if len(set(successor.values())) != len(domain):
        raise ValueError('step must be injective on the domain')
    predecessor = {y: x for x, y in successor.items() if y in members}
    escape = {x: 1 for x, y in successor.items() if y not in members}
    queue = deque(escape)
    while queue:
        y = queue.popleft()
        if y in predecessor:
            x = predecessor[y]
            if x in escape:
                raise AssertionError('an injective path acquired two exit times')
            escape[x] = escape[y]+1
            queue.append(x)
    unseen, cycles = members-escape.keys(), []
    for root in sorted(unseen):
        if root not in unseen:
            continue
        current, cycle = root, []
        while not cycle or current != root:
            cycle.append(current)
            unseen.remove(current)
            current = successor[current]
        cycles.append(cycle)
    maximum = max(escape.values(), default=0)
    witness = min((x for x, t in escape.items() if t == maximum), default=None)
    return {'cycles': cycles, 'escape_histogram': dict(sorted(Counter(escape.values()).items())),
            'maximum_escape_time': maximum, 'maximum_escape_witness': witness,
            'step_evaluations': len(domain)}
