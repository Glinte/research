"""Exact root-seeded filters on supplied coordinate scopes and tree bags.

The bags cover every scope and every edge of the physical coordinate
path. Expanding each bag by one neighbor makes inverse-sweep projections
local. Prefix masses enforce the Catalan domain without a reference orbit.
Completion certifies an invariant domain, not necessarily the root cycle.
"""

from collections import defaultdict
from dataclasses import dataclass


class ScopeLimit(Exception):
    def __init__(self, work):
        self.work = dict(work)
        super().__init__('sparse-scope projection cap reached; result incomplete')


def _validate(width, scopes, bags, edges):
    if type(width) is not int or width < 1 or not bags:
        raise ValueError('positive width and nonempty tree bags required')
    for family in (scopes, bags):
        if any(not row or tuple(sorted(set(row))) != tuple(row)
               or any(type(i) is not int or not 0 <= i < width for i in row)
               for row in family):
            raise ValueError('nonempty, sorted, distinct coordinate sets required')
    if len(set(scopes)) != len(scopes):
        raise ValueError('distinct scopes required')
    adjacent = [set() for _ in bags]
    if len(edges) != len(bags)-1:
        raise ValueError('tree edge count required')
    for edge in edges:
        if len(edge) != 2:
            raise ValueError('two endpoints per tree edge required')
        a, b = edge
        if (any(type(i) is not int or not 0 <= i < len(bags) for i in edge)
                or a == b or b in adjacent[a]):
            raise ValueError('invalid or repeated tree edge')
        adjacent[a].add(b)
        adjacent[b].add(a)
    reached, stack = set(), [0]
    while stack:
        i = stack.pop()
        if i not in reached:
            reached.add(i)
            stack.extend(adjacent[i]-reached)
    if len(reached) != len(bags):
        raise ValueError('connected tree required')
    bagsets = list(map(set, bags))
    for i in range(width):
        containing = {j for j, bag in enumerate(bagsets) if i in bag}
        if not containing:
            raise ValueError('every coordinate must occur')
        links = sum(a in containing and b in containing for a, b in edges)
        if links != len(containing)-1:
            raise ValueError('coordinate occurrences must form a connected subtree')
    for scope in list(scopes)+[(i, i+1) for i in range(width-1)]:
        if not any(set(scope) <= bag for bag in bagsets):
            raise ValueError('bags must cover every scope and every physical path edge')
    return adjacent


def _contract(bags, edges):
    """Contract contained neighboring bags, preserving the tree decomposition."""
    sets = {i: set(bag) for i, bag in enumerate(bags)}
    adjacent = {i: set() for i in sets}
    for a, b in edges:
        adjacent[a].add(b)
        adjacent[b].add(a)
    while len(sets) > 1:
        pair = next(((i, j) for i in sorted(sets) for j in sorted(adjacent[i])
                     if sets[i] <= sets[j]), None)
        if pair is None:
            break
        i, j = pair
        for other in adjacent[i]-{j}:
            adjacent[other].remove(i)
            adjacent[other].add(j)
            adjacent[j].add(other)
        adjacent[j].remove(i)
        del adjacent[i], sets[i]
    numbering = {old: new for new, old in enumerate(sorted(sets))}
    return (tuple(tuple(sorted(sets[i])) for i in sorted(sets)),
            tuple(sorted((numbering[i], numbering[j]) for i in sets
                         for j in adjacent[i] if i < j)))


@dataclass(frozen=True)
class Layout:
    width: int
    scopes: tuple
    base_bags: tuple
    base_edges: tuple
    bags: tuple
    edges: tuple
    order: tuple
    parent: tuple
    children: tuple
    image_owner: tuple
    terminal_owner: int
    include_prefix_mass: bool


def prepare_layout(width, scopes, bags, edges, include_prefix_mass=False):
    if type(include_prefix_mass) is not bool:
        raise ValueError('boolean prefix-mass option required')
    scopes, bags, edges = tuple(map(tuple, scopes)), tuple(map(tuple, bags)), tuple(map(tuple, edges))
    _validate(width, scopes, bags, edges)
    expanded = [tuple(sorted({j for i in bag for j in (i-1, i, i+1) if 0 <= j < width}))
                for bag in bags]
    expanded, expanded_edges = _contract(expanded, edges)
    neighbors = [tuple(sorted({j for i in scope for j in (i-1, i, i+1) if 0 <= j < width}))
                 for scope in scopes]
    adjacent = _validate(width, tuple(dict.fromkeys(neighbors)), expanded, expanded_edges)
    parent = [-1]*len(expanded)
    order, stack = [], [0]
    while stack:
        i = stack.pop()
        order.append(i)
        for j in sorted(adjacent[i], reverse=True):
            if j != parent[i]:
                parent[j] = i
                stack.append(j)
    children = tuple(tuple(j for j in sorted(adjacent[i]) if parent[j] == i)
                     for i in range(len(expanded)))
    owners = tuple(next(j for j, bag in enumerate(expanded) if set(scope) <= set(bag))
                   for scope in neighbors)
    return Layout(width, scopes, bags, edges, expanded, expanded_edges, tuple(order),
                  tuple(parent), children, owners,
                  next(j for j, bag in enumerate(expanded) if width-1 in bag),
                  include_prefix_mass)


def standard_layout(width, shape='mirror', include_prefix_mass=False):
    """Uniform width-two bag families with arbitrarily distant coordinates."""
    if type(width) is not int or width < 1 or shape not in ('path', 'fan', 'mirror', 'balanced'):
        raise ValueError('positive width and a supported layout shape required')
    if width == 1:
        bags, edges = [(0,)], []
    elif shape in ('path', 'fan'):
        bags = [tuple(sorted({i, i+1} | ({0} if shape == 'fan' else set())))
                for i in range(width-1)]
        edges = [(i-1, i) for i in range(1, len(bags))]
    elif shape == 'mirror':
        bags = []
        for left in range(width//2):
            right = width-1-left
            bags.append(tuple(sorted({left, left+1, right})))
            if right-left >= 2:
                bags.append(tuple(sorted({left+1, right-1, right})))
        edges = [(i-1, i) for i in range(1, len(bags))]
    else:
        bags, edges = [], []

        def build(left, right, parent=None):
            middle = (left+right)//2
            bag = (left, right) if right-left == 1 else (left, middle, right)
            index = len(bags)
            bags.append(bag)
            if parent is not None:
                edges.append((parent, index))
            if right-left > 1:
                build(left, middle, index)
                build(middle, right, index)

        build(0, width-1)
    bags, edges = _contract(bags, edges)
    return prepare_layout(width, bags, bags, edges, include_prefix_mass)


def scope_features(state, scopes, include_prefix_mass=False):
    if not include_prefix_mass:
        return tuple(tuple(state[i] for i in scope) for scope in scopes)
    mass, cells = 0, []
    for value in state:
        mass += value
        cells.append((value, mass))
    return tuple(tuple(cells[i] for i in scope) for scope in scopes)


def scope_projection(layout, tables, work_cap=None):
    """Count D, count its terminal ones, and compute every scope of I(D)."""
    n, scopes = layout.width, layout.scopes
    with_mass = layout.include_prefix_mass

    def valid_cell(value):
        if with_mass:
            return (type(value) is tuple and len(value) == 2
                    and all(type(v) is int and 0 <= v <= n for v in value))
        return type(value) is int and 0 <= value <= n

    if len(tables) != len(scopes) or any(type(row) is not tuple or len(row) != len(scope)
            or any(not valid_cell(v) for v in row)
            for scope, table in zip(scopes, tables) for row in table):
        raise ValueError('valid scope tables required')
    if work_cap is not None and (type(work_cap) is not int or work_cap < 1):
        raise ValueError('positive work cap required')
    work = dict(path_trials=0, cell_trials=0, mass_trials=0, separator_tests=0,
                stored_rows=0, live_rows=0, flux_evaluations=0)

    def charge(category):
        work[category] += 1
        if work_cap is not None and sum(work.values()) > work_cap:
            raise ScopeLimit(work)

    def result(total=0, terminal=0, images=None):
        return {'states': total, 'terminal_states': terminal,
                'image_tables': [set() for _ in scopes] if images is None else images,
                'base_bag_size': max(map(len, layout.base_bags)),
                'expanded_bag_size': max(map(len, layout.bags)),
                'expanded_bags': len(layout.bags), 'include_prefix_mass': with_mass, **work,
                'work_units': sum(work.values())}

    domains = [set(range(n-i+1)) for i in range(n)]
    prefix_domains = [set(range(i+1, n+1)) for i in range(n)]
    unary_pairs = [None for _ in range(n)]
    for scope, table in zip(scopes, tables):
        for offset, i in enumerate(scope):
            domains[i].intersection_update(row[offset][0] if with_mass else row[offset]
                                           for row in table)
            if with_mass:
                prefix_domains[i].intersection_update(row[offset][1] for row in table)
                projected = {row[offset] for row in table}
                unary_pairs[i] = projected if unary_pairs[i] is None else unary_pairs[i] & projected
    if any(not values for values in domains+prefix_domains):
        return result()
    # Exact unary (cell,prefix-mass) path support, before the wider scopes.
    # This prevents independent projections of the same pair from creating
    # avoidable candidate assignments, without using any reference orbit.
    reachable, forward = {0}, []
    for i in range(n):
        pairs = set()
        for previous in sorted(reachable):
            for value in sorted(domains[i]):
                charge('path_trials')
                following = previous+value
                if (following in prefix_domains[i]
                        and (unary_pairs[i] is None or (value, following) in unary_pairs[i])):
                    pairs.add((value, following))
        forward.append(pairs)
        reachable = {mass for _, mass in pairs}
    live, pairs_by_cell = {n}, [set() for _ in range(n)]
    for i in range(n-1, -1, -1):
        pairs_by_cell[i] = {(value, mass) for value, mass in forward[i] if mass in live}
        live = {mass-value for value, mass in pairs_by_cell[i]}
    if not all(pairs_by_cell):
        return result()
    domains = [{value for value, _ in pairs} for pairs in pairs_by_cell]
    prefix_domains = [{mass for _, mass in pairs} for pairs in pairs_by_cell]
    domains = [tuple(sorted(values)) for values in domains]
    minimum, maximum = [0], [0]
    for values in domains:
        minimum.append(minimum[-1]+values[0])
        maximum.append(maximum[-1]+values[-1])
    lower = [max(i+1, minimum[i+1], n-(maximum[n]-maximum[i+1]), min(prefix_domains[i]))
             for i in range(n)]
    upper = [min(n, maximum[i+1], n-(minimum[n]-minimum[i+1]), max(prefix_domains[i]))
             for i in range(n)]
    if any(a > b for a, b in zip(lower, upper)):
        return result()
    prefixes = [[{row[:j] for row in table} for j in range(len(scope)+1)]
                for scope, table in zip(scopes, tables)]
    offsets = [{cell: i for i, cell in enumerate(bag)} for bag in layout.bags]
    separators = [() if p < 0 else tuple(sorted(set(layout.bags[i]) & set(layout.bags[p])))
                  for i, p in enumerate(layout.parent)]

    def key(row, node, cells):
        return tuple((row[offsets[node][i]][0], row[offsets[node][i]][1]) for i in cells)

    def candidates(node):
        bag = layout.bags[node]
        events = [[] for _ in bag]
        for q, scope in enumerate(scopes):
            if set(scope) <= set(bag):
                places = tuple(offsets[node][i] for i in scope)
                for j, position in enumerate(places):
                    events[position].append((places[:j+1], prefixes[q][j+1]))
        row, values = [], []

        def visit(position, previous, mass):
            if position == len(bag):
                yield tuple(row)
                return
            i = bag[position]
            gap_min = minimum[i]-minimum[previous+1]
            gap_max = maximum[i]-maximum[previous+1]
            for value in domains[i]:
                charge('cell_trials')
                values.append(value)
                if with_mass or all(tuple(values[j] for j in places) in allowed
                                    for places, allowed in events[position]):
                    lo = max(gap_min, i-mass, lower[i]-mass-value)
                    hi = min(gap_max, upper[i]-mass-value, n-mass-value)
                    for gap in range(lo, hi+1):
                        charge('mass_trials')
                        following = mass+gap+value
                        if (value, following) not in pairs_by_cell[i]:
                            continue
                        row.append((value, following))
                        if not with_mass or all(tuple(row[j] for j in places) in allowed
                                                for places, allowed in events[position]):
                            yield from visit(position+1, i, following)
                        row.pop()
                values.pop()

        yield from visit(0, -1, 0)

    messages, rows = {}, {}
    for node in reversed(layout.order):
        message, accepted = defaultdict(lambda: [0, 0]), []
        for row in candidates(node):
            total = terminal = 1
            child_keys = []
            for child in layout.children[node]:
                charge('separator_tests')
                child_key = key(row, node, separators[child])
                child_counts = messages[child].get(child_key)
                if child_counts is None:
                    total = 0
                    break
                total *= child_counts[0]
                terminal *= child_counts[1]
                child_keys.append(child_key)
            if not total:
                continue
            if node == layout.terminal_owner:
                terminal *= row[offsets[node][n-1]][0] == 1
            parent_key = key(row, node, separators[node])
            message[parent_key][0] += total
            message[parent_key][1] += terminal
            accepted.append((row, parent_key, tuple(child_keys)))
            charge('stored_rows')
        messages[node], rows[node] = dict(message), accepted
    total, terminal = messages[0].get((), (0, 0))
    images = [set() for _ in scopes]
    live_separators = [set() for _ in layout.bags]
    if total:
        live_separators[0].add(())
    owned = [[] for _ in layout.bags]
    for q, owner in enumerate(layout.image_owner):
        owned[owner].append(q)
    for node in layout.order:
        for row, parent_key, child_keys in rows[node]:
            if parent_key not in live_separators[node]:
                continue
            charge('live_rows')
            for child, child_key in zip(layout.children[node], child_keys):
                live_separators[child].add(child_key)
            values = {i: row[j][0] for j, i in enumerate(layout.bags[node])}
            inverse, fluxes = {}, {}

            def flux(i):
                if not 0 <= i < n-1:
                    return 0
                if i not in fluxes:
                    charge('flux_evaluations')
                    fluxes[i] = values[i]*int(values[i+1] == 0)-int(values[i] > 0)
                return fluxes[i]

            for q in owned[node]:
                for i in scopes[q]:
                    if i not in inverse:
                        inverse[i] = values[i]+flux(i-1)-flux(i)
                images[q].add(tuple((inverse[i], row[offsets[node][i]][1]-flux(i))
                                    if with_mass else inverse[i] for i in scopes[q]))
    return result(total, terminal, images)


def scope_closure(layout, work_cap=None, round_cap=None, stop_above=None):
    for cap in (work_cap, round_cap, stop_above):
        if cap is not None and (type(cap) is not int or cap < 1):
            raise ValueError('positive optional caps required')
    root = (layout.width,)+(0,)*(layout.width-1)
    tables = [{row} for row in scope_features(root, layout.scopes, layout.include_prefix_mass)]
    rounds, total_work = [], 0
    common = {'width': layout.width, 'base_bag_size': max(map(len, layout.base_bags)),
              'expanded_bag_size': max(map(len, layout.bags)),
              'scope_count': len(layout.scopes), 'include_prefix_mass': layout.include_prefix_mass}
    while round_cap is None or len(rounds) < round_cap:
        remaining = None if work_cap is None else work_cap-total_work
        if remaining is not None and remaining < 1:
            return {**common, 'status': 'incomplete', 'reason': 'work_cap', 'rounds': rounds,
                    'attempted_work_units': total_work}
        try:
            projection = scope_projection(layout, tables, remaining)
        except ScopeLimit as error:
            return {**common, 'status': 'incomplete', 'reason': 'work_cap', 'rounds': rounds,
                    'attempted_work_units': total_work+sum(error.work.values())}
        added = sum(len(new-old) for old, new in zip(tables, projection['image_tables']))
        total_work += projection['work_units']
        rounds.append({k: v for k, v in projection.items() if k != 'image_tables'})
        rounds[-1].update(new_entries=added, table_entries=sum(map(len, tables)))
        summary = {**common, 'states': projection['states'],
                   'terminal_states': projection['terminal_states'],
                   'rounds': rounds, 'total_work_units': total_work}
        if stop_above is not None and projection['states'] > stop_above:
            return {**summary, 'status': 'domain_threshold', 'threshold': stop_above,
                    'domain_is_closed': added == 0}
        if not added:
            return {**summary, 'status': 'complete', 'tables': tables,
                    'canonical_exactness': 'requires_representation_on_supplied_scopes'}
        for table, image in zip(tables, projection['image_tables']):
            table.update(image)
    return {**common, 'status': 'incomplete', 'reason': 'round_cap', 'rounds': rounds,
            'attempted_work_units': total_work}
