"""An explicit-state alternative for evaluating large family exponents.

This pays for all C_m Catalan states. Its cost is logarithmic in q,d but
exponential in the remaining dimension m; the table is never a free
long-sweep oracle.
"""

from snaperz import catalan_number, states, sweep
from arithmetic_return_family import exchange, work_ledger


def permutation_power(permutation, exponent, work):
    result = list(range(len(permutation)))
    current = list(permutation)
    while exponent:
        if exponent & 1:
            result = [current[i] for i in result]
            work["permutation_entry_updates"] += len(result)
        exponent >>= 1
        if exponent:
            current = [current[i] for i in current]
            work["permutation_entry_updates"] += len(current)
    return result


def table_count(dimension, d, q, max_states=100000):
    if min(dimension, max_states) < 1 or min(d, q) < 0:
        raise ValueError("invalid dimension, exponents, or state budget")
    required = catalan_number(dimension)
    if required > max_states:
        return {"status": "state_budget", "dimension": dimension,
                "required_states": required, "max_states": max_states}
    configurations = list(states(dimension))
    index = {state: i for i, state in enumerate(configurations)}
    a = [index[sweep(state)] for state in configurations]
    p = [index[(state[0],) + sweep(state[1:])] for state in configurations]
    exchange_work = work_ledger()
    e = [index[exchange(state, exchange_work)] for state in configurations]
    work = {"states_constructed": required, "permutation_entry_updates": 0,
            "transition_tables": 3, "family_states_visited": 0,
            "transition_gate_evaluations": required * (dimension - 1 + max(0, dimension - 2))
                + exchange_work["gate_evaluations"],
            "maximum_exponent_bits": max(d.bit_length(), q.bit_length())}
    aq, pd = permutation_power(a, q, work), permutation_power(p, d, work)
    f = [pd[aq[target]] for target in e]
    work["permutation_entry_updates"] += required
    root = index[(dimension,) + (0,) * (dimension - 1)]
    current, duration = root, 0
    while True:
        duration += configurations[current][0] + d + q
        current = f[current]
        work["family_states_visited"] += 1
        if current == root:
            break
    return {"status": "exact_family_cycle", "dimension": dimension, "d": d, "q": q,
            "weighted_root_period": duration, "statistics": work,
            "scope": "weighted F cycle; physical canonical interpretation requires a reduction certificate"}
