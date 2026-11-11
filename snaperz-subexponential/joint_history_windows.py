"""Exact counts and invariant closure for joint space-time window tables.

A table entry is a tuple of w columns, each holding occupancies at times
0,...,h. The column-wise sweep diagram has one extra time layer for image
projection. Completed diagrams count each input state once. Construction
starts from the root history, not a supplied canonical orbit.
"""

from collections import defaultdict

from snaperz import sweep


class JointProjectionLimit(Exception):
    def __init__(self, candidates, gates, edges):
        self.candidates, self.gates, self.edges = candidates, gates, edges
        super().__init__('joint-history candidate budget reached; projection incomplete')


def validate_dimensions(width, window, horizon):
    if (type(width) is not int or type(window) is not int or type(horizon) is not int
            or not 1 <= window <= width or horizon < 0):
        raise ValueError('positive width, valid window, and nonnegative horizon required')


def validate_tables(width, window, horizon, tables):
    validate_dimensions(width, window, horizon)
    if len(tables) != width-window+1:
        raise ValueError('one table per window required')
    if any(len(word) != window or any(len(column) != horizon+1 or
           any(type(v) is not int or not 0 <= v <= width for v in column) for column in word)
           for table in tables for word in table):
        raise ValueError('invalid joint-history table entry')


def history_patches(state, window, horizon):
    state = tuple(state)
    validate_dimensions(len(state), window, horizon)
    history = [state]
    for _ in range(horizon):
        history.append(sweep(history[-1]))
    columns = tuple(zip(*history))
    return [columns[i:i+window] for i in range(len(state)-window+1)]


def joint_projection(width, window, horizon, tables, work_cap=None):
    """Count D(T) and project A(D(T)) using consistent sweep columns.

    Guess only the h+1 constrained time layers. The last image layer is
    emitted by a streaming sweep, with one-column delay. Candidate tests
    and local gate evaluations both consume the explicit work budget.
    """
    validate_tables(width, window, horizon, tables)
    if work_cap is not None and (type(work_cap) is not int or work_cap < 1):
        raise ValueError('positive integer work budget required')
    domains = [None]*width
    for start, table in enumerate(tables):
        for offset in range(window):
            columns = {word[offset] for word in table}
            i = start+offset
            domains[i] = columns if domains[i] is None else domains[i] & columns
    domains = [sorted(domain) for domain in domains]
    prefixes = [[{word[:length] for word in table} for length in range(window+1)]
                for table in tables]
    # Input mass, h+1 carriers, last w constrained columns, and last w-1
    # values emitted by the extra image layer.
    initial = (0, (), (), ())
    counts, edge_layers = {initial: 1}, []
    edges, nodes, candidates, gates = 0, 1, 0, 0

    def budget():
        if work_cap is not None and candidates+gates > work_cap:
            raise JointProjectionLimit(candidates, gates, edges)

    for position in range(width):
        following, layer_edges = defaultdict(int), []
        for source, multiplicity in counts.items():
            mass, old_carriers, history, output_memory = source
            for column in domains[position]:
                candidates += 1
                budget()
                new_mass = mass+column[0]
                if not position+1 <= new_mass <= width:
                    continue
                if position == width-1 and new_mass != width:
                    continue
                input_word = history+(column,)
                if any(input_word[-(position-start+1):] not in prefixes[start][position-start+1]
                       for start in range(max(0, position-window+1),
                                          min(position, width-window)+1)):
                    continue
                tag = None
                if position == 0:
                    carriers, new_output_memory = column, ()
                else:
                    carriers = []
                    for t, (carrier, incoming) in enumerate(zip(old_carriers, column)):
                        gates += 1
                        budget()
                        if carrier == 0:
                            emitted, carry = 0, incoming
                        elif carrier == 1:
                            emitted, carry = incoming+1, 0
                        else:
                            emitted, carry = carrier-1, incoming+1
                        if (t < horizon and emitted != history[-1][t+1]) or carry > width:
                            break
                        carriers.append(carry)
                    else:
                        carriers = tuple(carriers)
                    if len(carriers) != horizon+1:
                        continue
                    output_word = output_memory+(emitted,)
                    new_output_memory = output_word[-(window-1):] if window > 1 else ()
                    if position >= window:
                        tag = (position-window, tuple(c[1:]+(value,) for c, value
                                                     in zip(history[-window:], output_word)))
                # Prefix mass in the next time layer follows from mass
                # conservation at the current carrier; no extra state needed.
                prefix_mass = new_mass
                for t in range(horizon):
                    prefix_mass += column[t+1]-carriers[t]
                    if not position+1 <= prefix_mass <= width:
                        break
                else:
                    if position == width-1 and carriers[:-1] != column[1:]:
                        continue
                    target = (new_mass, carriers, input_word[-window:], new_output_memory)
                    following[target] += multiplicity
                    layer_edges.append((source, target, tag))
                    edges += 1
        counts = following
        nodes += len(counts)
        edge_layers.append(layer_edges)
    image_tables = [set() for _ in tables]
    live = set(counts)
    for _, carriers, history, output_memory in live:
        output_word = output_memory+(carriers[-1],)
        image_tables[-1].add(tuple(c[1:]+(value,) for c, value in zip(history, output_word)))
    for layer_edges in reversed(edge_layers):
        previous = set()
        for source, target, tag in layer_edges:
            if target in live:
                previous.add(source)
                if tag is not None:
                    i, word = tag
                    image_tables[i].add(word)
        live = previous
    return {'states': sum(counts.values()),
            'terminal_states': sum(value for state, value in counts.items() if state[2][-1][0] == 1),
            'image_tables': image_tables, 'dag_edges': edges, 'dag_nodes': nodes,
            'candidate_tests': candidates, 'gate_evaluations': gates, 'work_units': candidates+gates}


def joint_closure(width, window, horizon, work_cap=None, round_cap=None, stop_above=None):
    """Least invariant joint-history window domain containing the root.

    Exact canonical counts still require the representation promise.
    A threshold violation rejects that promise even before closure.
    """
    validate_dimensions(width, window, horizon)
    for value in (work_cap, round_cap, stop_above):
        if value is not None and (type(value) is not int or value < 1):
            raise ValueError('positive integer budgets and threshold required')
    root = (width,)+(0,)*(width-1)
    tables = [{word} for word in history_patches(root, window, horizon)]
    common = {'width': width, 'window': window, 'horizon': horizon,
              'seed_sweeps': horizon, 'seed_gate_evaluations': horizon*(width-1)}
    rounds, work, edges, nodes = [], 0, 0, 0
    while round_cap is None or len(rounds) < round_cap:
        remaining = None if work_cap is None else work_cap-work
        if remaining is not None and remaining < 1:
            return {**common, 'status': 'incomplete', 'reason': 'work_cap',
                    'rounds': rounds, 'attempted_work_units': work, 'total_dag_edges': edges}
        try:
            result = joint_projection(width, window, horizon, tables, remaining)
        except JointProjectionLimit as error:
            return {**common, 'status': 'incomplete', 'reason': 'work_cap', 'rounds': rounds,
                    'attempted_work_units': work+error.candidates+error.gates,
                    'total_dag_edges': edges+error.edges}
        work += result['work_units']
        edges += result['dag_edges']
        nodes += result['dag_nodes']
        added = sum(len(new-old) for old, new in zip(tables, result['image_tables']))
        rounds.append({key: value for key, value in result.items() if key != 'image_tables'})
        rounds[-1].update(new_entries=added, table_entries=sum(map(len, tables)))
        summary = {**common, 'states': result['states'], 'terminal_states': result['terminal_states'],
                   'rounds': rounds, 'total_work_units': work,
                   'total_dag_edges': edges, 'total_dag_nodes': nodes}
        if stop_above is not None and result['states'] > stop_above:
            return {**summary, 'status': 'domain_threshold', 'threshold': stop_above,
                    'domain_is_closed': added == 0}
        if added == 0:
            return {**summary, 'status': 'complete', 'tables': tables,
                    'canonical_exactness': 'requires_joint_history_representation_promise'}
        for old, new in zip(tables, result['image_tables']):
            old.update(new)
    return {**common, 'status': 'incomplete', 'reason': 'round_cap', 'rounds': rounds,
            'attempted_work_units': work, 'total_dag_edges': edges}
