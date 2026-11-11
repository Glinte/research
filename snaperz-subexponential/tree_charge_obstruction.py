"""Exact geometry certificates for a failed tree-based rotor encoding.

The theorem concerns additive charge in the descriptors below, not every
nonlinear tree representation. No rotor simulator or fast counter is built.
"""

from collections import Counter

from pair_charge_clock import BASE_HORIZON, lifted_state, phase_trade
from pair_marginal_obstruction import initial_history
from sixteen_section import is_catalan


def checked_state(state):
    state = tuple(state)
    if not is_catalan(state):
        raise ValueError('a nonempty Catalan state is required')
    return state


def tree_coordinates(state):
    """Return (degree, prefix mass, parent, subtree end, depth) per node.

    Append the implicit last leaf to the preorder degree sequence. Node
    indices and inclusive subtree endpoints run from zero to n. The root
    has parent -1. Depth is returned for validation and scope controls;
    the charge theorem uses ONLY the first four fields jointly.
    """
    state = checked_state(state)
    stack, rows, ends, mass = [], [], [None] * (len(state) + 1), 0
    for i, degree in enumerate(state + (0,)):
        if stack:
            stack[-1][1] -= 1
        parent = stack[-1][0] if stack else -1
        rows.append((degree, mass, parent, len(stack)))
        mass += degree
        stack.append([i, degree])
        while stack and stack[-1][1] == 0:
            vertex, _ = stack.pop()
            ends[vertex] = i
    assert not stack and all(end is not None for end in ends)
    return tuple((degree, mass, parent, ends[i], depth)
                 for i, (degree, mass, parent, depth) in enumerate(rows))


def dyck_coordinates(state):
    """Return (bit, height before bit, matching position) at all 2n sites.

    The word is 1**x[0] 0 ... 1**x[n-1] 0. Matching is the usual stack
    matching of opening and closing parentheses, with zero-based sites.
    """
    state = checked_state(state)
    word = tuple(bit for degree in state for bit in (1,) * degree + (0,))
    stack, heights, partners, height = [], [], [None] * len(word), 0
    for i, bit in enumerate(word):
        heights.append(height)
        if bit:
            stack.append(i)
            height += 1
        else:
            opening = stack.pop()
            partners[opening], partners[i] = i, opening
            height -= 1
    assert not stack and height == 0
    return tuple(zip(word, heights, partners))


def grafted_tree_coordinates(block, copies, tail=()):
    """Predict coordinates of block**copies + tail by rightmost-leaf grafts.

    This is a geometry identity for arbitrary Catalan blocks and tails,
    not a dynamics shortcut. It deliberately does not parse the full tree.
    """
    block = checked_state(block)
    tail = checked_state(tail) if tail else ()
    if type(copies) is not int or copies < 1:
        raise ValueError('a positive integer copy count is required')
    base = tree_coordinates(block)
    width, total = len(block), copies * len(block) + len(tail)
    terminal_parent, terminal_depth = base[-1][2], base[-1][4]
    result = []
    for b in range(copies):
        offset = b * width
        for i, (degree, mass, parent, end, depth) in enumerate(base[:-1]):
            if i:
                parent += offset
            elif b:
                parent = offset - width + terminal_parent
            result.append((degree, offset + mass, parent,
                           total if end == width else offset + end,
                           b * terminal_depth + depth))
    offset = copies * width
    if tail:
        for i, (degree, mass, parent, end, depth) in enumerate(tree_coordinates(tail)):
            parent = offset + parent if i else offset - width + terminal_parent
            result.append((degree, offset + mass, parent, offset + end,
                           copies * terminal_depth + depth))
    else:
        result.append((0, total, offset - width + terminal_parent, total,
                       copies * terminal_depth))
    return tuple(result)


def grafted_dyck_coordinates(block, copies, tail=()):
    """Predict the word geometry by concatenating balanced Dyck words."""
    block = checked_state(block)
    tail = checked_state(tail) if tail else ()
    if type(copies) is not int or copies < 1:
        raise ValueError('a positive integer copy count is required')
    base, result = dyck_coordinates(block), []
    for b in range(copies):
        result.extend((bit, height, partner + b * len(base))
                      for bit, height, partner in base)
    if tail:
        result.extend((bit, height, partner + copies * len(base))
                      for bit, height, partner in dyck_coordinates(tail))
    return tuple(result)


def charge_cancellation(rows, trade):
    """Check integer histograms for every position and complete descriptor.

    Cancellation certifies arbitrary functions of each descriptor with
    values in ANY abelian group. No division or sampled feature fit is used.
    """
    trade = tuple(trade)
    if not trade or any(type(t) is not int or type(c) is not int for t, c in trade):
        raise ValueError('a nonempty integer trade is required')
    trees = {t: tree_coordinates(rows[t]) for t, _ in trade}
    words = {t: dyck_coordinates(rows[t]) for t, _ in trade}
    sizes = {len(row) for row in trees.values()}
    if len(sizes) != 1:
        raise ValueError('all states must have the same width')
    checks = insertions = 0
    for name, data in (('tree', trees), ('dyck', words)):
        for i in range(len(next(iter(data.values())))):
            counts = Counter()
            for t, coefficient in trade:
                descriptor = data[t][i][:4] if name == 'tree' else data[t][i]
                counts[descriptor] += coefficient
                insertions += 1
            checks += 1
            residual = [(key, value) for key, value in sorted(counts.items()) if value]
            if residual:
                return dict(cancels=False, family=name, position=i, residual=residual,
                            descriptor_checks=checks, histogram_insertions=insertions)
    return dict(cancels=True, descriptor_checks=checks, histogram_insertions=insertions)


def base_certificate():
    """Verify the finite part of the all-width proof using 435 sweeps."""
    history = initial_history(16, BASE_HORIZON)
    trade = phase_trade()
    assert len(trade) == 14 and sum(c for _, c in trade) == 0
    assert sum(t * c for t, c in trade) == 4
    assert all(t % 2 == 1 for t, _ in trade)
    assert all(x[-1] == 0 for x in history[1:])
    assert max(x[0] for x in history) <= 15
    assert all(tree_coordinates(history[t])[-1][2] == 8 for t, _ in trade)
    check = charge_cancellation(history, trade)
    assert check['cancels']
    return history, dict(
        width=16, literal_sweeps=BASE_HORIZON, literal_gates=15 * BASE_HORIZON,
        trade=trade, coefficient_sum=0, time_moment=4,
        terminal_leaf_parent_on_trade_support=8, cancellation=check,
        states=[dict(time=t, coefficient=c, state=history[t]) for t, c in trade])


def lifted_certificate(width, history):
    """Check one lifted integer relation and both independent geometry laws."""
    copies, remainder = divmod(width, 16)
    rows = {t: lifted_state(width, t, history) for t, _ in phase_trade()}
    tail = () if remainder == 0 else (1,) if remainder == 1 else (2, 0)
    for t, _ in phase_trade():
        assert tree_coordinates(rows[t]) == grafted_tree_coordinates(history[t], copies, tail)
        assert dyck_coordinates(rows[t]) == grafted_dyck_coordinates(history[t], copies, tail)
    check = charge_cancellation(rows, phase_trade())
    assert check['cancels']
    return dict(width=width, copies=copies, tail_width=remainder,
                geometry_states_checked=len(rows), cancellation=check)
