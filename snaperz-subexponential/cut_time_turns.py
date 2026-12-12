"""Last-particle reconstruction and shared pile sizes at a projected turn."""

from dataclasses import dataclass
from math import comb

from cut_time_anchor import EMPTY, Trace


def head_count(width, head):
    """Catalan words with prescribed positive first occupancy."""
    if not 1 <= head <= width:
        return 0
    return head * comb(2*width-head, width) // (2*width-head)


def _split(root, i):
    """Split after i letters without expanding the shared word."""
    left = right = EMPTY
    node = root
    while 0 < i < node.length:
        if i < node.left.length:
            right = node.right.then(right)
            node = node.left
        else:
            left = left.then(node.left)
            i -= node.left.length
            node = node.right
    if i == 0:
        return left, node.then(right)
    return left.then(node), right


def _stats(root):
    # First letter, minimum, maximum, any strict increase internally.
    data = {}
    todo = [root]
    while todo:
        node = todo.pop()
        if node in data:
            continue
        if node.length == 1:
            data[node] = node.last, node.last, node.last, False
        elif node.left in data and node.right in data:
            a, b = data[node.left], data[node.right]
            data[node] = (a[0], min(a[1], b[1]), max(a[2], b[2]),
                          a[3] or b[3] or node.left.last < b[0])
        else:
            todo.extend((node, node.right, node.left))
    return data


@dataclass(frozen=True)
class Departure:
    phase: int
    maximum: int
    shared: int
    shifted: Trace  # positive-time positions beginning with the fall


def departure(driver):
    """Locate a fall from the maximum in one periodic position word."""
    if not driver.length:
        raise ValueError("nonempty walk required")
    data = _stats(driver)
    _, low, c, _ = data[driver]
    if low == c:
        raise ValueError("nonconstant walk required")
    # Start just after the first observed maximum, skip any remaining plateau.
    node = driver
    phase = 1
    while node.length > 1:
        if data[node.left][2] == c:
            node = node.left
        else:
            phase += node.left.length
            node = node.right
    first, last = _split(driver, phase)
    node = last.then(first)
    data = _stats(node)
    while node.length > 1:
        if data[node.left][1] < c:
            node = node.left
        else:
            phase += node.left.length
            node = node.right
    phase %= driver.length
    first, last = _split(driver, phase)
    shifted = last.then(first)
    data = _stats(shifted)
    r = c
    ticks = 0
    todo = [shifted]
    while todo:
        node = todo.pop()
        if data[node][0] > r:
            break
        if data[node][3]:
            todo.extend((node.right, node.left))
        else:
            ticks += node.length
            r = node.last
    return Departure(phase, c, ticks - (c-r), shifted)


def _last_path(word, start):
    """Compose the adjacent swaps at the supplied new penultimate positions."""
    rows = {}
    todo = [(word, start)]
    while todo:
        key = todo.pop()
        if key in rows:
            continue
        node, q = key
        if node.length == 1:
            r = node.last
            if q < r:
                raise ValueError("inconsistent position word")
            rows[key] = Trace.letter(2*r+1-q if q <= r+1 else q)
            continue
        first = node.left, q
        if first not in rows:
            todo.extend((key, first))
            continue
        second = node.right, rows[first].last
        if second not in rows:
            todo.extend((key, second))
        else:
            rows[key] = rows[first].then(rows[second])
    return rows[word, start]


def last_trace(driver):
    """Given the penultimate position lap, recover a nonconstant last position.

    Both positions are promised nonconstant and realized by one ordinary orbit.
    Either one or multiple copies of the penultimate period are allowed.
    """
    turn = departure(driver)
    if turn.shared > 1:
        raise ValueError("more than one particle beyond the penultimate rank")
    q = turn.maximum + 1 - turn.shared
    trace = _last_path(turn.shifted, q)
    if trace.last != q:
        raise ValueError("inconsistent periodic tail")
    first, last = _split(trace, driver.length-turn.phase)
    return last.then(first)
