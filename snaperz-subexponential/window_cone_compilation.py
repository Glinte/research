"""Compile forward joint-window constraints into static inverse-cone tables.

For horizon h the new represented set is A^h D, not generally D.
The extra terminal table tests (A^-h y)[-1]=1, preserving the original
terminal-one count. Invariant domains are unchanged by the translation.
"""

from itertools import product

from arithmetic_return_family import inverse_sweep
from joint_history_windows import validate_tables
from window_support_closure import sweep_projection


class ConeCompilationLimit(Exception):
    def __init__(self, candidates, gates):
        self.candidates, self.gates = candidates, gates
        super().__init__('window-cone compilation cap reached; tables incomplete')


def compile_cones(width, window, horizon, tables, work_cap=None):
    validate_tables(width, window, horizon, tables)
    if work_cap is not None and (type(work_cap) is not int or work_cap < 1):
        raise ValueError('positive compilation cap required')
    span = min(width, window+2*horizon)
    owners = [[] for _ in range(width-span+1)]
    for start in range(width-window+1):
        owner = max(0, min(start-horizon, width-span))
        assert owner <= max(0, start-horizon)
        assert min(width, start+window+horizon) <= owner+span
        owners[owner].append(start)
    compiled = [set() for _ in owners]
    terminal_last = set()
    candidates = gates = 0

    def budget():
        if work_cap is not None and candidates+gates > work_cap:
            raise ConeCompilationLimit(candidates, gates)

    for owner, assigned in enumerate(owners):
        for word in product(range(width+1), repeat=span):
            candidates += 1
            budget()
            # A mass above n cannot occur in a Catalan completion.
            if sum(word) > width:
                continue
            state = (0,)*owner+word+(0,)*(width-owner-span)
            history = [state]
            for _ in range(horizon):
                gates += width-1
                budget()
                state = inverse_sweep(state)
                history.append(state)
            if any(tuple(tuple(history[t][i] for t in range(horizon, -1, -1))
                         for i in range(start, start+window)) not in tables[start]
                   for start in assigned):
                continue
            compiled[owner].add(word)
            if owner == width-span and history[-1][-1] == 1:
                terminal_last.add(word)
    terminal_tables = list(compiled)
    terminal_tables[-1] = terminal_last
    return {'width': width, 'window': window, 'horizon': horizon, 'span': span,
            'tables': compiled, 'terminal_tables': terminal_tables,
            'candidate_words': candidates, 'inverse_gate_evaluations': gates,
            'work_units': candidates+gates,
            'represented_set': 'A^h D; equal to D when D is invariant'}


def count_compiled(result, edge_cap=None):
    width, span = result['width'], result['span']
    whole = sweep_projection(width, span, result['tables'], edge_cap)
    terminal = sweep_projection(width, span, result['terminal_tables'], edge_cap)
    return {'states': whole['states'], 'terminal_states': terminal['states'],
            'whole_projection_edges': whole['dag_edges'],
            'terminal_projection_edges': terminal['dag_edges']}
