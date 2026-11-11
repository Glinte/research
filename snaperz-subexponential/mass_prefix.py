"""Exact one-step ECO projection, and its exponential memoryless closure.

Clipping cumulative mass at m is repeated deletion of the rightmost peak.
Every projected sweep is A_m or P_m, where P stops before the rightmost
positive coordinate. Each alternative has an explicit Catalan completion.
Choosing a new completion at each step need not describe one full orbit.
"""

from collections import deque

from snaperz import sweep


def project(state, retained):
    """Project a Catalan state to its first retained units of mass."""
    if type(retained) is not int or not 1 <= retained <= len(state):
        raise ValueError("retained width must be an integer in 1..len(state)")
    remaining, out = retained, []
    for value in state[:retained]:
        if type(value) is not int or value < 0:
            raise ValueError("nonnegative integer occupancies required")
        amount = min(value, remaining)
        out.append(amount)
        remaining -= amount
    if remaining:
        raise ValueError("the supplied prefix is not Catalan")
    return tuple(out)


def partial_sweep(state):
    """P: update only gates strictly before the last occupied coordinate."""
    last = max(i for i, value in enumerate(state) if value)
    out = list(state)
    for i in range(last):
        if out[i] == 1:
            out[i], out[i + 1] = out[i + 1] + 1, 0
        elif out[i] >= 2:
            out[i] -= 1
            out[i + 1] += 1
    return tuple(out)


def successors(state):
    ordinary, held = sweep(state), partial_sweep(state)
    return (ordinary,) if ordinary == held else (ordinary, held)


def completion(state, hold=False, extra=1):
    """A concrete larger Catalan state realizing the chosen projected step.

    The two one-unit lifts are the bottom and top ECO fibres. Further
    appended ones retain the projection and its next output.
    """
    if type(extra) is not int or extra < 1:
        raise ValueError("a positive number of extra cells required")
    if hold:
        state = tuple(state)
        last = max(i for i, value in enumerate(state) if value)
        lifted = state[:last] + (state[last] + 1,) + state[last + 1:] + (0,)
    else:
        lifted = tuple(state) + (1,)
    return lifted + (1,) * (extra - 1)


def composition_path(parts):
    """Construct a short abstract root path to (1,parts,zeros).

    A release appends a one to the positive suffix. A hold increments its
    last part. This encodes every ordered composition of m-1 distinctly.
    """
    parts = tuple(parts)
    if not parts or any(type(value) is not int or value < 1 for value in parts):
        raise ValueError("a nonempty composition with positive integer parts required")
    width = sum(parts) + 1
    root = (width,) + (0,) * (width - 1)
    current, controls, history = sweep(root), ["release"], [root]
    history.append(current)
    for index, part in enumerate(parts):
        if index:
            current = sweep(current)
            controls.append("release")
            history.append(current)
        for _ in range(part - 1):
            current = partial_sweep(current)
            controls.append("hold")
            history.append(current)
    expected = (1,) + parts + (0,) * (width - len(parts) - 1)
    assert current == expected and len(controls) == width - 1
    return {"width": width, "parts": parts, "controls": controls,
            "states": history, "endpoint": expected}


def compositions(total):
    """Enumerate only when auditing small constructive certificates."""
    if total < 1:
        raise ValueError("positive total required")
    if total == 1:
        yield (1,)
        return
    for first in range(1, total):
        for rest in compositions(total - first):
            yield (first,) + rest
    yield (total,)


def root_closure(width, state_budget=100000):
    """Explicit A/P closure, with honest budgets and no physical-period claim."""
    if type(width) is not int or type(state_budget) is not int or min(width, state_budget) < 1:
        raise ValueError("positive integer width and state budget required")
    lower = 1 if width == 1 else 1 << (width - 2)
    if lower > state_budget:
        return {"status": "state_budget_lower_bound", "width": width,
                "proved_state_lower_bound": lower, "state_budget": state_budget,
                "states": (), "state_expansions": 0, "gate_evaluations": 0}
    root = (width,) + (0,) * (width - 1)
    seen, pending, expansions, gates = {root}, deque([root]), 0, 0
    while pending:
        current = pending.popleft()
        expansions += 1
        gates += width - 1 + max(i for i, value in enumerate(current) if value)
        for following in successors(current):
            if following not in seen:
                if len(seen) == state_budget:
                    return {"status": "state_budget", "width": width,
                            "proved_state_lower_bound": max(lower, len(seen) + 1),
                            "state_budget": state_budget, "states": tuple(sorted(seen)),
                            "state_expansions": expansions, "gate_evaluations": gates}
                seen.add(following)
                pending.append(following)
    return {"status": "closed", "width": width,
            "proved_state_lower_bound": lower, "state_budget": state_budget,
            "states": tuple(sorted(seen)), "state_expansions": expansions,
            "gate_evaluations": gates}
