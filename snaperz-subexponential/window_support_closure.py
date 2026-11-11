"""Construct the least invariant consecutive-window domain containing R_n.

No precomputed orbit is supplied. Complete fixed-point counts are upper
bounds on canonical counts, and are exact under the window-representability
promise explained in window-support-constructor.md. Intermediate domains
need not contain the full orbit. At full window width, a relation table
itself stores the orbit. Completion alone does not certify the promise.
"""

from collections import defaultdict


class ProjectionLimit(Exception):
    """An incomplete projection calculation supplies no closure certificate."""

    def __init__(self, edges):
        self.edges = edges
        super().__init__('projection edge cap reached; result incomplete')


def validate_tables(width, window, tables):
    if (type(width) is not int or type(window) is not int
            or not 1 <= window <= width or len(tables) != width-window+1):
        raise ValueError('valid width, window, and one table per window required')
    if any(len(t) != window or any(type(v) is not int or not 0 <= v <= width for v in t)
           for table in tables for t in table):
        raise ValueError('invalid window tuple')


def coordinate_domains(width, window, tables):
    domains = [set(range(width+1)) for _ in range(width)]
    for start, table in enumerate(tables):
        for offset in range(window):
            domains[start+offset].intersection_update(t[offset] for t in table)
    return [sorted(domain) for domain in domains]


def sweep_projection(width, window, tables, edge_cap=None):
    """Count the domain and compute all exact window projections of its image.

    A layered DAG retains input mass, the last w-1 input coordinates,
    the sweep carrier, and the last w-1 emitted output coordinates.
    Backward coaccessibility removes incomplete prefixes before collecting
    output tuples. Parallel edges are retained, so counting is exact.
    """
    validate_tables(width, window, tables)
    if edge_cap is not None and (type(edge_cap) is not int or edge_cap < 1):
        raise ValueError('positive edge cap required')
    domains = coordinate_domains(width, window, tables)
    prefixes = [[{t[:length] for t in table} for length in range(window+1)]
                for table in tables]
    initial = (0, (), 0, ())
    counts = {initial: 1}
    edge_layers = []
    edge_count, node_count, terminal_count = 0, 1, 0
    keep = window-1
    for position in range(width):
        following = defaultdict(int)
        edges = []
        for source, multiplicity in counts.items():
            mass, input_memory, carrier, output_memory = source
            for value in domains[position]:
                new_mass = mass+value
                if new_mass < position+1 or new_mass > width:
                    continue
                if position == width-1 and new_mass != width:
                    continue
                input_tuple = input_memory+(value,)
                # Check every already-read prefix of an active window. This
                # is exact lookahead, and avoids expanding a full-window
                # table into all combinations of its coordinate domains.
                if any(input_tuple[-(position-start+1):] not in prefixes[start][position-start+1]
                       for start in range(max(0, position-keep),
                                          min(position, width-window)+1)):
                    continue
                tag = None
                if position == 0:
                    new_carrier, new_output_memory = value, ()
                else:
                    if carrier == 0:
                        emitted, new_carrier = 0, value
                    elif carrier == 1:
                        emitted, new_carrier = value+1, 0
                    else:
                        emitted, new_carrier = carrier-1, value+1
                    output_tuple = output_memory+(emitted,)
                    if position-1 >= keep:
                        tag = (position-1-keep, output_tuple)
                    new_output_memory = output_tuple[-keep:] if keep else ()
                target = (new_mass, input_tuple[-keep:] if keep else (),
                          new_carrier, new_output_memory)
                following[target] += multiplicity
                edges.append((source, target, tag))
                edge_count += 1
                if edge_cap is not None and edge_count > edge_cap:
                    raise ProjectionLimit(edge_count)
                if position == width-1 and value == 1:
                    terminal_count += multiplicity
        edge_layers.append(edges)
        counts = following
        node_count += len(counts)
    projected = [set() for _ in tables]
    live = set(counts)
    # The final carrier is the last output coordinate and needs its own tag.
    for _, _, carrier, output_memory in live:
        projected[-1].add(output_memory+(carrier,))
    for edges in reversed(edge_layers):
        previous = set()
        for source, target, tag in edges:
            if target not in live:
                continue
            previous.add(source)
            if tag is not None:
                start, output_tuple = tag
                projected[start].add(output_tuple)
        live = previous
    return {'states': sum(counts.values()), 'terminal_states': terminal_count,
            'image_tables': projected, 'dag_nodes': node_count,
            'dag_edges': edge_count}


def root_tables(width, window):
    if type(width) is not int or type(window) is not int or not 1 <= window <= width:
        raise ValueError('1 <= window <= width required')
    root = (width,)+(0,)*(width-1)
    return [{root[i:i+window]} for i in range(width-window+1)]


def invariant_closure(width, window, edge_cap=None, round_cap=None, stop_above=None):
    """Construct the least invariant window domain, not necessarily O_n.

    A cap returns status 'incomplete'. A complete result counts an invariant
    root-containing domain and does not assert canonical membership.
    If stop_above is exceeded, the current domain already proves that the
    least invariant window domain is larger than that supplied threshold.
    """
    tables = root_tables(width, window)
    if round_cap is not None and (type(round_cap) is not int or round_cap < 1):
        raise ValueError('positive round cap required')
    if stop_above is not None and (type(stop_above) is not int or stop_above < 1):
        raise ValueError('positive domain-size threshold required')
    rounds, total_edges, total_nodes = [], 0, 0
    while round_cap is None or len(rounds) < round_cap:
        remaining = None if edge_cap is None else edge_cap-total_edges
        if remaining is not None and remaining < 1:
            return {'status': 'incomplete', 'reason': 'edge_cap', 'rounds': rounds,
                    'completed_projection_edges': total_edges,
                    'attempted_projection_edges': total_edges}
        try:
            projection = sweep_projection(width, window, tables, remaining)
        except ProjectionLimit as error:
            return {'status': 'incomplete', 'reason': 'edge_cap', 'rounds': rounds,
                    'completed_projection_edges': total_edges,
                    'attempted_projection_edges': total_edges+error.edges}
        total_edges += projection['dag_edges']
        total_nodes += projection['dag_nodes']
        new_entries = sum(len(new-old) for old, new in zip(tables, projection['image_tables']))
        rounds.append({'input_states': projection['states'],
                       'input_terminal_states': projection['terminal_states'],
                       'table_entries': sum(map(len, tables)), 'new_entries': new_entries,
                       'dag_nodes': projection['dag_nodes'], 'dag_edges': projection['dag_edges']})
        if stop_above is not None and projection['states'] > stop_above:
            return {'status': 'domain_threshold', 'width': width, 'window': window,
                    'states': projection['states'], 'threshold': stop_above,
                    'rounds': rounds, 'total_dag_nodes': total_nodes,
                    'total_dag_edges': total_edges,
                    'domain_is_closed': new_entries == 0}
        if new_entries == 0:
            return {'status': 'complete', 'width': width, 'window': window,
                    'states': projection['states'], 'terminal_states': projection['terminal_states'],
                    'canonical_exactness': 'requires_window_representability_promise',
                    'tables': tables, 'rounds': rounds,
                    'total_dag_nodes': total_nodes, 'total_dag_edges': total_edges}
        for table, image in zip(tables, projection['image_tables']):
            table.update(image)
    return {'status': 'incomplete', 'reason': 'round_cap', 'rounds': rounds,
            'completed_projection_edges': total_edges,
            'attempted_projection_edges': total_edges}
