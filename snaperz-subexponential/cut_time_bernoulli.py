"""Finite equalities used by the one-bond Bernoulli coding proofs."""


def row_step(row, incoming, left):
    """Update a finite interval given its left bit and incoming right symbol."""
    out = list(row)
    for i in reversed(range(len(row))):
        if not (row[i - 1] if i else left):
            out[i], incoming = incoming, row[i]
    return tuple(out), incoming


def vertical(row, boundary, left=0):
    """Observe the interval with the left control reset to each preceding output."""
    trace = []
    for b in boundary:
        row, left = row_step(row, b, left)
        trace.append(left)
    return tuple(trace), row


def frontier(row, boundary):
    """Drop the left bit whenever its new value needs an unseen control."""
    lost = []
    if len(row) < len(boundary):
        raise ValueError("need at least one initial bit per step")
    for b in boundary:
        tail, u = row_step(row[1:], b, row[0])
        drop = int(u != row[0])
        row = tail if drop else (u,) + tail
        lost.append(drop)
    return tuple(lost), row


def inverse_segment(segment):
    """Old site bits and bond symbols after a three-zero reset."""
    if tuple(segment[:3]) != (0, 0, 0):
        raise ValueError("a 000 reset is required")
    right = []
    control = symbol = 0
    for new in segment[3:]:
        control, symbol = (new, symbol) if control else (symbol, new)
        right.append((control, symbol))
    return tuple(right)


def response(trace):
    """Triangular region to the right of a moving separator at the first time."""
    row = (0,)
    for b in trace:
        tail, u = row_step(row, b, 0)
        if u:
            raise AssertionError("the marker cannot emit a one here")
        row = (0,) + tail
    return row
