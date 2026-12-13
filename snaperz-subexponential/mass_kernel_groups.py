"""Measure grouped marker arrivals and the terminal completion bound literally."""

from collections import Counter
from typing import NamedTuple

from erasure_completion_counter import count_completions
from mass_kernel_blocks import blocks


class Census(NamedTuple):
    completions: int
    slots: int
    arrivals: int
    direct: int
    largest: int


def terminal_groups(n):
    """Count direct terminal departures grouped by the arrival of their markers."""
    if type(n) is not int or n < 2:
        raise ValueError("width at least two required")
    counts = Counter()
    for block in blocks(n):
        if not block.left and block.right == n-1:
            arrival = block.phase+1+len(block.digits)+sum(block.digits)
            counts[arrival] += 1
    return counts


def census(n):
    """Compare the terminal groups against erasure completion intervals."""
    groups = terminal_groups(n)
    data = count_completions(n, 2*4**n, retain_jumps=True)
    slots = 0
    for jump in data["jumps"]:
        surplus = 0
        for size in jump["state"]:
            surplus += size-1
            slots += int(surplus == 0)
    return Census(len(data["jumps"]), slots, len(groups), sum(groups.values()),
                  max(groups.values()))
