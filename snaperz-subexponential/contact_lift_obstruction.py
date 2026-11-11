"""Periodic one-particle compatibility for supplied A/P contact histories.

The graph is necessary for a higher-width ordinary realization. A cycle
in it is only a controlled lift, not a certificate of such a realization.
No ordinary period is discovered by this supplied-word construction.
"""

from collections import Counter
from dataclasses import dataclass

from controlled_peak import fibre_update, height
from erasure_marginal_clock import natural
from erasure_profiles import catalan
from mass_prefix import partial_sweep
from snaperz import sweep


CONTROLLED_SIX = (
    (1, 1, 2, 0, 2, 0),
    (2, 0, 1, 3, 0, 0),
    (1, 2, 0, 3, 0, 0),
    (3, 0, 0, 2, 1, 0),
    (2, 1, 0, 1, 1, 1),
)
SILENT_EIGHT = (1, 1, 2, 0, 3, 0, 1, 0)
CONTACT_RELATION = (0, 0, 1, 1, -1, -1)


class LiftLimit(RuntimeError):
    def __init__(self, reason, work):
        super().__init__(reason)
        self.work = dict(work)


@dataclass
class PeriodicLift:
    width: int
    period: int
    upper_controls: tuple
    nodes: tuple
    edges: dict
    components: tuple
    cyclic_nodes: frozenset
    work: dict

    @property
    def terminal_cyclic_nodes(self):
        return frozenset(node for node in self.cyclic_nodes if node[1] == 0)

    def summary(self):
        return dict(width=self.width, supplied_period=self.period,
                    upper_controls=self.upper_controls, vertices=len(self.nodes),
                    labeled_edges=sum(map(len, self.edges.values())),
                    cyclic_vertices=len(self.cyclic_nodes),
                    terminal_cyclic_vertices=len(self.terminal_cyclic_nodes),
                    periodic_controlled_lift_possible=bool(self.cyclic_nodes),
                    terminal_visiting_controlled_lift_possible=bool(self.terminal_cyclic_nodes),
                    work=self.work)


def compile_lift(cycle, *, upper_controls=('A', 'P'), vertex_cap=200_000,
                 operation_cap=10_000_000):
    """Compile every periodic one-particle lift, including longer periods.

    With both upper controls allowed, absence of a terminal cyclic vertex
    excludes erodible ordinary realizations at EVERY width above the input
    width. With only A allowed, the graph tests ordinary lifts of exactly
    one additional particle. A cap raises LiftLimit and yields no verdict.
    """
    natural(vertex_cap, 'vertex_cap')
    natural(operation_cap, 'operation_cap')
    upper_controls = tuple(upper_controls)
    if upper_controls not in (('A',), ('P',), ('A', 'P')):
        raise ValueError('upper controls must be A, P, or A and P')
    work = Counter()

    def charge(kind, amount=1):
        work[kind] += amount
        work['selected_operations'] += amount
        if work['selected_operations'] > operation_cap:
            raise LiftLimit('operation_cap', work)

    cycle = tuple(tuple(state) for state in cycle)
    if not cycle or not cycle[0]:
        raise ValueError('a nonempty cyclic word of nonempty Catalan states is required')
    n, p = len(cycle[0]), len(cycle)
    for state in cycle:
        charge('validation_coordinates', len(state))
        if len(state) != n:
            raise ValueError('all states must have the same width')
        catalan(state)

    data, nodes = [], []
    for phase, state in enumerate(cycle):
        charge('height_coordinates', n)
        h = height(state)
        if len(nodes) + h + 1 > vertex_cap:
            raise LiftLimit('vertex_cap', work)
        charge('vertices', h + 1)
        nodes.extend((phase, fibre) for fibre in range(h + 1))
        charge('base_sweeps', 2)
        charge('base_gates', n - 1 + n - h)
        charge('partial_boundary_coordinates', n)
        ordinary, stopped = sweep(state), partial_sweep(state)
        following = cycle[(phase + 1) % p]
        charge('base_comparison_coordinates', 2 * n)
        allow_a, allow_p = ordinary == following, stopped == following
        if not (allow_a or allow_p):
            raise ValueError('the supplied word has an edge outside A/P')
        charge('height_coordinates', n)
        data.append((h, height(ordinary) - h, allow_a, allow_p))

    nodes = tuple(nodes)
    edges, reverse = {node: [] for node in nodes}, {node: [] for node in nodes}
    for node in nodes:
        phase, fibre = node
        h, delta, allow_a, allow_p = data[phase]
        charge('lower_control_tests')
        if not (allow_p if fibre == h else allow_a):
            continue
        for control in upper_controls:
            charge('fibre_table_queries')
            after = fibre_update(h, fibre, delta, control == 'P')
            target = ((phase + 1) % p, after)
            assert target in reverse
            edges[node].append((target, control))
            reverse[target].append(node)
            charge('edge_references', 2)

    # Iterative Kosaraju: periods of lifts may be arbitrary multiples of p.
    # Testing only fixed points after one supplied lap would be unsound.
    visited, order = set(), []
    for root in nodes:
        charge('forward_roots')
        if root in visited:
            continue
        visited.add(root)
        stack = [(root, 0)]
        while stack:
            node, index = stack[-1]
            charge('forward_stack_steps')
            if index == len(edges[node]):
                order.append(node)
                stack.pop()
                continue
            stack[-1] = (node, index + 1)
            target = edges[node][index][0]
            if target not in visited:
                visited.add(target)
                stack.append((target, 0))

    visited, components, cyclic = set(), [], set()
    for root in reversed(order):
        charge('reverse_roots')
        if root in visited:
            continue
        visited.add(root)
        stack, component = [root], []
        while stack:
            node = stack.pop()
            component.append(node)
            charge('reverse_stack_steps')
            for target in reverse[node]:
                charge('reverse_edge_steps')
                if target not in visited:
                    visited.add(target)
                    stack.append(target)
        component = tuple(component)
        components.append(component)
        charge('component_references', len(component))
        if len(component) > 1 or any(target == root for target, _ in edges[root]):
            cyclic.update(component)
    return PeriodicLift(n, p, upper_controls, nodes,
                        {node: tuple(out) for node, out in edges.items()},
                        tuple(components), frozenset(cyclic), dict(work))


def silent_product(suffix):
    """An ordinary nonerodible realization of CONTROLLED_SIX's projection.

    The five-cycle on SILENT_EIGHT is checked in the independent audit.
    Its permanent final zero makes every supplied Catalan suffix independent.
    """
    suffix = catalan(tuple(suffix), allow_empty=True)
    return SILENT_EIGHT + suffix
