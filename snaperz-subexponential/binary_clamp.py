"""Extremal and mass-constrained Fredkin sweep return clocks."""

from collections import deque

from pulse_lift_clock import root_erasure


def advance(word, supply):
    """Sweep a binary string with a supplied last bit and discard the last output."""
    bits = list(word) + [supply]
    for i in range(len(word) - 1):
        if bits[i] == "1":
            bits[i + 1], bits[i + 2] = bits[i + 2], bits[i + 1]
    return "".join(bits[:-1])


def erasure_bound(n, width):
    """Earliest return to n leading ones with free supply at a proper cut."""
    if n < 1 or not n <= width <= 2 * n:
        raise ValueError("require 1 <= n <= width <= 2*n")
    s = width - n
    return n - s + root_erasure(s).times[-1] if s else 1


def constrained_return(n, width):
    """Shortest return with at most n marks in the retained word plus input.

    Breadth-first reference search. The number of retained words can be
    exponential in width.
    """
    if n < 1 or not n <= width <= 2 * n - 1:
        raise ValueError("require 1 <= n <= width <= 2*n-1")
    root = "1" * n + "0" * (width - n)
    todo = deque([(root, 0)])
    seen = {root}
    while todo:
        word, t = todo.popleft()
        for supply in "0" if word.count("1") == n else "01":
            successor = advance(word, supply)
            if successor == root:
                return t + 1
            if successor not in seen:
                seen.add(successor)
                todo.append((successor, t + 1))
    raise AssertionError("closed trajectory should always be admissible")
