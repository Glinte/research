"""Exact construction for a window filter checked at several sweep times.

A table need not define an invariant set. The represented domain is the
set passing it at times 0,...,h. The constructor closes that domain from
the root. Completion still does not prove that it contains only one cycle.
"""

from collections import defaultdict

from snaperz import sweep
from window_support_closure import (
    ProjectionLimit, coordinate_domains, root_tables, validate_tables,
)


def temporal_projection(width, window, horizon, tables, edge_cap=None):
    """Count D_h(T) and project A^(h+1)(D_h(T)) onto the same windows.

    Compose h+1 streaming sweep transducers. Layers 0,...,h must pass
    the filter; layer h+1 supplies the next allowed tuples. Backward
    coaccessibility prevents rejected late completions adding tuples.
    """
    validate_tables(width, window, tables)
    if type(horizon) is not int or horizon < 0:
        raise ValueError('nonnegative integer horizon required')
    if edge_cap is not None and (type(edge_cap) is not int or edge_cap < 1):
        raise ValueError('positive edge cap required')
    last_layer = horizon+1
    keep = window-1
    domains = coordinate_domains(width, window, tables)
    prefixes = [[{t[:length] for t in table} for length in range(window+1)]
                for table in tables]

    def feed(carriers, memories, layer, position, value):
        """Feed one value, cascading any emitted values to later layers."""
        while True:
            word = memories[layer]+(value,)
            if layer <= horizon and any(
                    word[-(position-start+1):] not in prefixes[start][position-start+1]
                    for start in range(max(0, position-keep), min(position, width-window)+1)):
                return False, None
            memories[layer] = word[-keep:] if keep else ()
            if layer == last_layer:
                return True, (position-keep, word) if position >= keep else None
            carrier = carriers[layer]
            if carrier == -1:
                carriers[layer] = value
                return True, None
            if carrier == 0:
                emitted, carriers[layer] = 0, value
            elif carrier == 1:
                emitted, carriers[layer] = value+1, 0
            else:
                emitted, carriers[layer] = carrier-1, value+1
            layer, position, value = layer+1, position-1, emitted

    initial = (0, (-1,)*(horizon+1), ((),)*(horizon+2), 0)
    counts, edge_layers = {initial: 1}, []
    edge_count, node_count = 0, 1
    # After all original inputs, flush each transducer's last carrier in
    # order. Earlier flushes make the next transducer's input complete.
    operations = [('read', i) for i in range(width)]+[('flush', j) for j in range(horizon+1)]
    for operation, index in operations:
        following, edges = defaultdict(int), []
        for source, multiplicity in counts.items():
            mass, old_carriers, old_memories, terminal = source
            values = domains[index] if operation == 'read' else (old_carriers[index],)
            for value in values:
                carriers, memories = list(old_carriers), list(old_memories)
                if operation == 'read':
                    new_mass = mass+value
                    if new_mass < index+1 or new_mass > width:
                        continue
                    if index == width-1 and new_mass != width:
                        continue
                    flag = int(value == 1) if index == width-1 else terminal
                    valid, tag = feed(carriers, memories, 0, index, value)
                else:
                    if value < 0:
                        raise AssertionError('flushing an incomplete transducer')
                    new_mass, flag = mass, terminal
                    carriers[index] = -1
                    valid, tag = feed(carriers, memories, index+1, width-1, value)
                if not valid:
                    continue
                target = (new_mass, tuple(carriers), tuple(memories), flag)
                following[target] += multiplicity
                edges.append((source, target, tag))
                edge_count += 1
                if edge_cap is not None and edge_count > edge_cap:
                    raise ProjectionLimit(edge_count)
        counts = following
        node_count += len(counts)
        edge_layers.append(edges)
    future = [set() for _ in tables]
    live = set(counts)
    for edges in reversed(edge_layers):
        previous = set()
        for source, target, tag in edges:
            if target in live:
                previous.add(source)
                if tag is not None:
                    start, word = tag
                    future[start].add(word)
        live = previous
    return {'states': sum(counts.values()),
            'terminal_states': sum(value for state, value in counts.items() if state[-1]),
            'future_tables': future, 'dag_nodes': node_count, 'dag_edges': edge_count}


def temporal_closure(width, window, horizon, edge_cap=None, round_cap=None, stop_above=None):
    """Least invariant domain of the form intersection_(t=0)^h A^-t B(T)."""
    tables = root_tables(width, window)
    if type(horizon) is not int or horizon < 0:
        raise ValueError('nonnegative integer horizon required')
    if round_cap is not None and (type(round_cap) is not int or round_cap < 1):
        raise ValueError('positive round cap required')
    if stop_above is not None and (type(stop_above) is not int or stop_above < 1):
        raise ValueError('positive threshold required')
    state = (width,)+(0,)*(width-1)
    for _ in range(horizon):
        state = sweep(state)
        for i, table in enumerate(tables):
            table.add(state[i:i+window])
    rounds, edges, nodes = [], 0, 0
    common = {'width': width, 'window': window, 'horizon': horizon,
              'seed_sweeps': horizon, 'seed_gates': horizon*(width-1)}
    while round_cap is None or len(rounds) < round_cap:
        remaining = None if edge_cap is None else edge_cap-edges
        if remaining is not None and remaining < 1:
            return {**common, 'status': 'incomplete', 'reason': 'edge_cap', 'rounds': rounds,
                    'attempted_dag_edges': edges}
        try:
            projection = temporal_projection(width, window, horizon, tables, remaining)
        except ProjectionLimit as error:
            return {**common, 'status': 'incomplete', 'reason': 'edge_cap', 'rounds': rounds,
                    'attempted_dag_edges': edges+error.edges}
        edges += projection['dag_edges']
        nodes += projection['dag_nodes']
        added = sum(len(new-old) for old, new in zip(tables, projection['future_tables']))
        rounds.append({'states': projection['states'], 'terminal_states': projection['terminal_states'],
                       'new_entries': added, 'table_entries': sum(map(len, tables)),
                       'dag_edges': projection['dag_edges'], 'dag_nodes': projection['dag_nodes']})
        result = {**common, 'rounds': rounds, 'states': projection['states'],
                  'terminal_states': projection['terminal_states'],
                  'total_dag_edges': edges, 'total_dag_nodes': nodes}
        if stop_above is not None and projection['states'] > stop_above:
            return {**result, 'status': 'domain_threshold', 'threshold': stop_above,
                    'domain_is_closed': added == 0}
        if added == 0:
            return {**result, 'status': 'complete', 'tables': tables,
                    'canonical_exactness': 'requires_temporal_filter_representation_promise'}
        for old, new in zip(tables, projection['future_tables']):
            old.update(new)
    return {**common, 'status': 'incomplete', 'reason': 'round_cap', 'rounds': rounds,
            'attempted_dag_edges': edges}
