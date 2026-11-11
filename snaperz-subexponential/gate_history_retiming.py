"""Exact time shifts for fixed gate orders, and a charged all-order cut test.

This constructs coordinate changes and short contact-clock certificates.
It does not accelerate the retained long interacting computation.
"""

from collections import Counter


class WorkLimit(Exception):
    pass


def validate_state(state):
    state = tuple(state)
    if len(state) < 2 or any(type(a) is not int or a < 0 for a in state):
        raise ValueError('at least two nonnegative integer coordinates required')
    return state


def gate_pair(a, b, inverse=False):
    if a == 0:
        return a, b
    if inverse:
        return (1, a-1) if b == 0 else (a+1, b-1)
    return (b+1, 0) if a == 1 else (a-1, b+1)


def order_heights(order):
    order = tuple(order)
    if not order or any(type(i) is not int for i in order) or sorted(order) != list(range(len(order))):
        raise ValueError('each gate index must occur once')
    position = [0]*len(order)
    for j, gate in enumerate(order):
        position[gate] = j
    heights = [0]
    for i in range(1, len(order)):
        heights.append(heights[-1]+(position[i] < position[i-1]))
    return tuple(heights)


def step(state, order=None, work=None, inverse=False):
    """One scheduled sweep and its gate inputs/outputs in forward convention.

    For inverse=True, undo the specified order; the recorded input/output
    pairs describe the forward events just undone.
    """
    state = list(validate_state(state))
    order = tuple(range(len(state)-1)) if order is None else tuple(order)
    order_heights(order)
    if len(order) != len(state)-1:
        raise ValueError('gate order has the wrong width')
    events = [None]*len(order)
    for i in reversed(order) if inverse else order:
        before = state[i], state[i+1]
        after = gate_pair(*before, inverse=inverse)
        state[i], state[i+1] = after
        events[i] = (after, before) if inverse else (before, after)
    if work is not None:
        name = 'inverse' if inverse else 'forward'
        work[name+'_sweeps'] += 1
        work[name+'_gates'] += len(order)
    return tuple(state), tuple(events)


def retime(state, order, work=None, undo=False):
    """Phi_h, or its inverse, by layered suffix gate words.

    Phi_h maps an ordinary state to the corresponding scheduled state.
    Its inverse decodes a scheduled endpoint. Both fix the canonical root.
    """
    state, order = list(validate_state(state)), tuple(order)
    heights = order_heights(order)
    if len(order) != len(state)-1:
        raise ValueError('gate order has the wrong width')
    starts = [i for i in range(1, len(heights)) if heights[i] > heights[i-1]]
    for start in reversed(starts) if undo else starts:
        gates = range(start, len(order)) if undo else range(len(order)-1, start-1, -1)
        for i in gates:
            state[i], state[i+1] = gate_pair(state[i], state[i+1], inverse=not undo)
            if work is not None:
                work['conjugation_gates'] += 1
    return tuple(state)


def prefix_formula(state, order, work=None):
    """Independent construction from a short ordinary inverse trajectory."""
    state = validate_state(state)
    heights = order_heights(order)
    if len(heights) != len(state)-1:
        raise ValueError('gate order has the wrong width')
    past = [state]
    for _ in range(heights[-1]):
        past.append(step(past[-1], work=work, inverse=True)[0])
    sums = [0]+[sum(past[heights[k-1]][:k]) for k in range(1, len(state))]+[sum(state)]
    return tuple(b-a for a, b in zip(sums, sums[1:]))


def terminal_potential(state, delay, work=None):
    if type(delay) is not int or delay < 0:
        raise ValueError('nonnegative integer delay required')
    current, result = validate_state(state), 0
    for _ in range(delay):
        current = step(current, work=work, inverse=True)[0]
        result += current[-1]
    return result


def prefix_reversal_order(width, delay):
    """This order realizes h_i=delay at every gate i>=delay."""
    if (type(width) is not int or width < 2 or type(delay) is not int
            or not 0 <= delay <= width-2):
        raise ValueError('valid width and delay required')
    return tuple(range(delay, -1, -1))+tuple(range(delay+1, width-1))


def optimal_inert_cut(initial, cuts, max_forward_sweeps=1000000):
    """Maximize first contact over every fixed order and every supplied cut.

    Discover the ordinary first contacts, then read at most n-2 inverse
    sweeps. Each cut needs only its possible integer gate delays, not an
    enumeration of orders. All source evolution and coordinate-change
    gates are charged. A cap failure is not a no-contact certificate.
    """
    initial = validate_state(initial)
    cuts = tuple(sorted(set(cuts)))
    if not cuts or any(type(k) is not int or not 1 <= k < len(initial) for k in cuts):
        raise ValueError('proper nonempty cuts required')
    if type(max_forward_sweeps) is not int or max_forward_sweeps < 1:
        raise ValueError('positive integer forward sweep cap required')
    work = Counter()
    pending, first = set(cuts), {}
    current = initial
    for time in range(1, max_forward_sweeps+1):
        current, events = step(current, work=work)
        for cut in tuple(pending):
            work['forward_contact_checks'] += 1
            before, after = events[cut-1]
            if before != after:
                first[cut] = time
                pending.remove(cut)
        if not pending:
            break
    else:
        raise WorkLimit('ordinary contact discovery exhausted its sweep cap')

    # past[back] describes the forward sweep numbered -back, with the
    # input state initial numbered zero. Undoing it supplies both pairs.
    current, past = initial, []
    for _ in range(max(cuts)-1):
        current, events = step(current, work=work, inverse=True)
        past.append(sum((before != after) << i for i, (before, after) in enumerate(events)))

    records = []
    for cut in cuts:
        earliest, waits = None, []
        for delay in range(cut):
            work['clock_candidates'] += 1
            if delay:
                work['past_activity_checks'] += 1
                if past[delay-1] & (1 << (cut-1)):
                    earliest = 1-delay
            waits.append(delay+(first[cut] if earliest is None else earliest))
        best = max(waits)
        records.append(dict(cut=cut, ordinary_first_contact=first[cut],
                            first_contacts_by_delay=waits, best_first_contact=best,
                            attaining_delay=waits.index(best),
                            general_upper_bound=first[cut]+cut-1))
    best = max(records, key=lambda row: (row['best_first_contact'], -row['cut']))
    order = prefix_reversal_order(len(initial), best['attaining_delay'])
    encoded = retime(initial, order, work)
    return dict(width=len(initial), input=initial, cuts=cuts, cut_records=records,
                best_cut=best['cut'], best_first_contact=best['best_first_contact'],
                independent_sweeps=best['best_first_contact']-1,
                attaining_order=order, attaining_heights=order_heights(order),
                encoded_input=encoded, past_activity_masks=past, work=dict(work),
                fixed_orders_enumerated=0, input_dependent_order_allowed=True,
                long_terminal_clock_supplied=False)
