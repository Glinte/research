"""Temporal coaccessibility for exact erodible contact columns.

Backward bitsets certify which partial temporal walks can close and
still attain a zero surplus. Enumeration visits only productive paths.
No spatial continuation or canonical-membership promise is inferred.
"""

from periodic_contact_transfer import contact_heights


class CoaccessBudget(Exception):
    def __init__(self, reason):
        super().__init__(reason)
        self.reason = reason


def column_work():
    return {"height_symbols": 0, "terminal_checks": 0,
            "dp_rows": 0, "walk_nodes": 0, "yielded_columns": 0}


def coaccessible_columns(period, flux, requirements, work,
                         max_dp_rows=1000000, max_walk_nodes=10000000):
    """Yield exactly the integrated generator's columns, with no dead walks.

    dp_rows counts backward time layers, each using a constant number of
    operations on O(period)-bit integers. walk_nodes counts explicit DFS
    nodes. Both are cumulative in the caller-supplied ledger.
    """
    heights = contact_heights(flux)
    work["height_symbols"] += period
    terminal = tuple(1-height for height in heights)
    work["terminal_checks"] += period
    if all(value >= 0 and requirements[t] in (-1, value)
           for t, value in enumerate(terminal)):
        work["yielded_columns"] += 1
        yield ((0,)*period,
               tuple(0 if terminal[(t+1) % period] else -1 for t in range(period)),
               terminal[0])

    full = (1 << (period+1))-1
    allowed, contacts = [], []
    for height, required in zip(heights, requirements):
        mask = full ^ ((1 << max(0, 1-height))-1)
        if required >= 0:
            mask &= 1 << required
        allowed.append(mask)
        contacts.append(1 << (1-height) if height <= 1 else 0)

    def predecessor(mask, t):
        sent = flux[t]
        shift = sent-1
        result = mask >> shift if shift >= 0 else mask << -shift
        result &= full ^ ((1 << max(0, 2-sent))-1)
        zero = -sent
        if 0 <= zero <= period and mask & 1:
            result |= 1 << zero
        reset = 1-sent
        if 0 <= reset <= period:
            lower = max(1, 3-heights[t]-reset)
            if mask >> lower:
                result |= 1 << reset
        return result & allowed[t] & full

    def choices(t, value, viable):
        before = value+flux[t]
        if before < 0:
            return 0
        if before == 0:
            return viable & 1
        if before == 1:
            lower = max(1, 3-heights[t]-value)
            return viable & (full ^ ((1 << lower)-1))
        after = before-1
        return viable & (1 << after) if after <= period else 0

    initial_values = allowed[0]
    while initial_values:
        bit = initial_values & -initial_values
        initial_values ^= bit
        first = bit.bit_length()-1
        closes, contacts_later = [0]*(period+1), [0]*(period+1)
        closes[period] = bit
        for t in range(period-1, -1, -1):
            if work["dp_rows"] == max_dp_rows:
                raise CoaccessBudget("dp_budget")
            work["dp_rows"] += 1
            closes[t] = predecessor(closes[t+1], t)
            contacts_later[t] = (predecessor(contacts_later[t+1], t)
                                 | (closes[t] & contacts[t]))
        if not contacts_later[0] & bit:
            continue

        occupancy, outgoing, following = [0]*period, [0]*period, [0]*period
        occupancy[0] = first

        def frame(t, contact_seen):
            if work["walk_nodes"] == max_walk_nodes:
                raise CoaccessBudget("walk_budget")
            work["walk_nodes"] += 1
            seen = contact_seen or bool(contacts[t] & (1 << occupancy[t]))
            viable = closes[t+1] if seen else contacts_later[t+1]
            mask = choices(t, occupancy[t], viable)
            assert mask  # Every visited prefix has a proved completion.
            return [t, mask, seen]

        stack = [frame(0, False)]
        while stack:
            t, mask, seen = stack[-1]
            if not mask:
                stack.pop()
                continue
            next_bit = mask & -mask
            stack[-1][1] ^= next_bit
            after = next_bit.bit_length()-1
            before = occupancy[t]+flux[t]
            outgoing[t] = before-after
            following[t] = -outgoing[t] if before == 1 else -1
            if t == period-1:
                work["yielded_columns"] += 1
                yield tuple(outgoing), tuple(following), first
            else:
                occupancy[t+1] = after
                stack.append(frame(t+1, seen))


def count_contact_columns(period, flux, requirements, max_cells=10000000):
    """Count complete admissible columns without enumerating their profiles.

    This counts temporal columns, not spatially completable suffixes.
    Integer suffix sums handle each reset's range of next occupancies.
    """
    heights = contact_heights(flux)
    work = {"count_cells": 0, "suffix_additions": 0, "dp_layers": 0,
            "terminal_checks": period}
    terminal = int(all(1-height >= 0 and requirements[t] in (-1, 1-height)
                       for t, height in enumerate(heights)))
    values = [((required,) if required >= 0 else range(max(0, 1-height), period+1))
              for height, required in zip(heights, requirements)]

    def previous(next_counts, t):
        suffix = [0]*(period+2)
        for value in range(period, -1, -1):
            suffix[value] = suffix[value+1]+next_counts[value]
            work["suffix_additions"] += 1
        result = [0]*(period+1)
        for value in values[t]:
            if work["count_cells"] == max_cells:
                raise CoaccessBudget("count_budget")
            work["count_cells"] += 1
            if not 0 <= value <= period or heights[t]+value < 1:
                continue
            before = value+flux[t]
            if before == 0:
                result[value] = next_counts[0]
            elif before == 1:
                lower = max(1, 3-heights[t]-value)
                result[value] = suffix[lower] if lower <= period else 0
            elif 2 <= before <= period+1:
                result[value] = next_counts[before-1]
        return result

    internal = 0
    try:
        for first in values[0]:
            if not 0 <= first <= period or heights[0]+first < 1:
                continue
            closes, with_contact = [0]*(period+1), [0]*(period+1)
            closes[first] = 1
            for t in range(period-1, -1, -1):
                work["dp_layers"] += 1
                closes = previous(closes, t)
                with_contact = previous(with_contact, t)
                contact_value = 1-heights[t]
                if 0 <= contact_value <= period:
                    with_contact[contact_value] = closes[contact_value]
            internal += with_contact[first]
    except CoaccessBudget as error:
        return {"status": error.reason, "work": work, "max_cells": max_cells}
    total = terminal+internal
    return {"status": "complete", "period": period, "terminal_columns": terminal,
            "internal_columns": internal, "total_columns": total,
            "rotation_class_lower_bound": (total+period-1)//period,
            "work": work, "max_cells": max_cells}
