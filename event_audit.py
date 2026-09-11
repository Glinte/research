"""Exact witnesses for the abelian event-count applicability audit.

These are structural diagnostics, not a period-counting algorithm.
Gate indices are zero based; events are (gate, kind, reset_payload).
"""

from collections import Counter


def gate(state, i):
    a = list(state)
    left, right = a[i:i + 2]
    if left == 0:
        event = (i, "zero", 0)
    elif left == 1:
        a[i], a[i + 1] = right + 1, 0
        event = (i, "reset", right)
    else:
        a[i] -= 1
        a[i + 1] += 1
        event = (i, "forward", 0)
    return tuple(a), event


def execute(state, word):
    trace = [state]
    counts = Counter()
    for i in word:
        state, event = gate(state, i)
        trace.append(state)
        counts[event] += 1
    return trace, counts


def balanced_root_word(n):
    """A first-root-return execution with n uses of each gate.

    It begins with one ordinary sweep but then changes the gate order.
    """
    if n < 2:
        raise ValueError("at least two cells are required")
    return (tuple(range(n - 1))
            + tuple(i for i in range(1, n - 1) for _ in range(n - 1))
            + (0,) * (n - 1))


def balance_residuals(n, counts):
    """Rightward net transfer and invocation total for each edge."""
    result = []
    for i in range(n - 1):
        transfer = calls = 0
        for (edge, kind, payload), count in counts.items():
            if edge == i:
                calls += count
                if kind == "forward":
                    transfer += count
                elif kind == "reset":
                    transfer -= payload * count
        result.append((transfer, calls))
    return result


def carry_processor(stored, incoming):
    """The exact pair gate as stored output plus an outgoing carry letter.

    Incoming carry is the left occupancy and stored state the right one.
    Zero is a real carry-letter value, not an absence of a message.
    """
    pair, _ = gate((incoming, stored), 0)
    return pair[0], Counter({pair[1]: 1})


def drain_processor(stored, incoming):
    """Candidate cell processor: receive one chip, or drain to the left."""
    if incoming == "chip":
        return stored + 1, Counter()
    if incoming == "drain":
        return 0, Counter({"left_chip": stored})
    raise ValueError("unknown input letter")


def process_word(processor, state, word):
    output = Counter()
    for letter in word:
        state, emitted = processor(state, letter)
        output.update(emitted)
    return state, +output


def commutativity_witness(processor, state, a, b):
    """Return both full outcomes; abelian axioms require their equality."""
    return (process_word(processor, state, (a, b)),
            process_word(processor, state, (b, a)))
