"""Finite spatial transfer for erodible states at any supplied period.

Every cut must attain zero surplus during the time circle. This fixes
its height from its flux word and removes the unbounded height counter.
Time rotation is an optional exact weighted quotient, not a phase oracle.
"""

from collections import Counter, defaultdict, deque
from dataclasses import dataclass

from root_terminal_observation import least_rotation
from short_cycle_count import column_choices


def contact_heights(flux):
    """The unique nonnegative periodic surplus with minimum zero."""
    total, sums = 0, []
    for value in flux:
        sums.append(total)
        total += value
    if not sums or total:
        raise ValueError("nonempty zero-sum flux word required")
    maximum = max(sums)
    return tuple(maximum-value for value in sums)


def canonical_frontier(flux, requirements):
    word, _ = least_rotation(tuple(zip(flux, requirements)))
    return tuple(a for a, _ in word), tuple(b for _, b in word)


def accepts(frontier):
    flux, requirements = frontier
    return not any(flux) and all(value <= 0 for value in requirements)


def can_continue(heights, requirements):
    # A required next occupancy must not make the next prefix negative.
    return all(value < 0 or heights[t]+value >= 1
               for t, value in enumerate(requirements))


class ContactNodeBudget(Exception):
    pass


def contact_columns(period, flux, requirements, work, max_nodes):
    """Generate only contact-normalized columns that may accept or continue.

    The terminal column is unique when it exists. For an internal column,
    enforce nonnegative surpluses and the next-prefix requirement while
    traversing time, before expanding further branches.
    """
    heights = contact_heights(flux)
    terminal = tuple(1-height for height in heights)
    work["terminal_checks"] += period
    if all(value >= 0 and requirements[t] in (-1, value)
           for t, value in enumerate(terminal)):
        following = tuple(0 if terminal[(t+1) % period] else -1
                          for t in range(period))
        yield (0,)*period, following, terminal[0]

    def allowed(t, value):
        return (0 <= value <= period and heights[t]+value >= 1
                and requirements[t] in (-1, value))

    def visit(occupancy, outgoing, following, has_contact):
        if work["temporal_walk_nodes"] == max_nodes:
            raise ContactNodeBudget
        work["temporal_walk_nodes"] += 1
        t = len(occupancy)-1
        value = occupancy[-1]
        before = value+flux[t]
        if before < 0:
            return
        next_height = heights[t]+value-1
        contact = has_contact or next_height == 0
        if t == period-1:
            choices = (occupancy[0],)
        elif before == 0:
            choices = (0,)
        elif before == 1:
            choices = range(max(1, 2-next_height), period+1)
        else:
            choices = (before-1,)
        for after in choices:
            if not allowed((t+1) % period, after):
                continue
            sent = before-after
            if before == 0 and sent != 0:
                continue
            if before == 1 and (sent > 0 or next_height-sent < 1):
                continue
            if before >= 2 and sent != 1:
                continue
            next_outgoing = outgoing+(sent,)
            next_required = following+(-sent if before == 1 else -1,)
            if t == period-1:
                if contact:
                    yield next_outgoing, next_required, occupancy[0]
            else:
                yield from visit(occupancy+(after,), next_outgoing,
                                 next_required, contact)

    for first in range(period+1):
        if allowed(0, first):
            yield from visit((first,), (), (), False)


@dataclass
class ContactGraph:
    period: int
    rotation_quotient: bool
    frontiers: tuple
    rows: tuple
    accepting: frozenset
    work: dict

    def counts(self, max_width):
        if type(max_width) is not int or max_width < 0:
            raise ValueError("nonnegative integer maximum width required")
        current, coefficients = {0: 1}, [1]
        for _ in range(max_width):
            following = defaultdict(int)
            for source, number in current.items():
                for target, multiplicity in self.rows[source]:
                    following[target] += number*multiplicity
            current = following
            coefficients.append(sum(number for target, number in current.items()
                                    if target in self.accepting))
        return coefficients

    def all_width_summary(self):
        """Decide polynomial versus infinite support on a completed graph."""
        reverse = [[] for _ in self.rows]
        for source, row in enumerate(self.rows):
            for target, _ in row:
                reverse[target].append(source)
        good = set(self.accepting)
        pending = deque(good)
        while pending:
            for source in reverse[pending.popleft()]:
                if source not in good:
                    good.add(source)
                    pending.append(source)
        indegree = {source: 0 for source in good}
        for source in good:
            for target, _ in self.rows[source]:
                if target in good:
                    indegree[target] += 1
        ready = deque(source for source, degree in indegree.items() if not degree)
        order = []
        while ready:
            source = ready.popleft()
            order.append(source)
            for target, _ in self.rows[source]:
                if target in good:
                    indegree[target] -= 1
                    if not indegree[target]:
                        ready.append(target)
        result = {"period_divisor": self.period,
                  "rotation_quotient": self.rotation_quotient,
                  "frontiers": len(self.rows),
                  "transitions": sum(map(len, self.rows)),
                  "successful_frontiers": len(good), "work": self.work}
        if len(order) != len(good):
            return {**result, "status": "infinitely_many_widths"}
        current, coefficients = {0: 1}, [1]
        while current:
            following = defaultdict(int)
            for source, number in current.items():
                for target, multiplicity in self.rows[source]:
                    if target in good:
                        following[target] += number*multiplicity
            current = following
            coefficients.append(sum(number for target, number in current.items()
                                    if target in self.accepting))
        while len(coefficients) > 1 and coefficients[-1] == 0:
            coefficients.pop()
        return {**result, "status": "finite_polynomial",
                "maximum_width": len(coefficients)-1,
                "coefficients": coefficients}


def contact_graph(period, rotation_quotient=True, max_frontiers=100000,
                  max_columns=3000000, max_nodes=10000000,
                  integrated_columns=True):
    """Build the exact graph, or return an inconclusive explicit budget result.

    max_columns counts yielded candidates; max_nodes separately caps the
    integrated generator's recursive visits. The optional original
    generator is retained as an independent check and has no node cap.
    None is a wall-clock bound. Partial graphs cannot certify counts.
    """
    if type(period) is not int or period < 1:
        raise ValueError("positive integer period required")
    if any(type(cap) is not int or cap < 1
           for cap in (max_frontiers, max_columns, max_nodes)):
        raise ValueError("positive integer budgets required")
    initial = ((0,)*period, (-1,)*period)
    indices, frontiers = {initial: 0}, [initial]
    pending, rows = deque([initial]), []
    work = {"candidate_columns": 0, "contact_rejections": 0,
            "next_prefix_rejections": 0, "rotation_canonicalizations": 0,
            "temporal_walk_nodes": 0, "terminal_checks": 0}

    def budget(reason):
        return {"status": reason, "period_divisor": period,
                "rotation_quotient": rotation_quotient,
                "stored_frontiers": len(frontiers), "completed_rows": len(rows),
                "max_frontiers": max_frontiers, "max_columns": max_columns,
                "max_nodes": max_nodes, "integrated_columns": integrated_columns,
                "work": work}

    while pending:
        flux, requirements = pending.popleft()
        heights, row = contact_heights(flux), Counter()
        if can_continue(heights, requirements):
            candidates = (contact_columns(period, flux, requirements, work, max_nodes)
                          if integrated_columns else
                          column_choices(period, flux, requirements))
            while True:
                try:
                    outgoing, following, first = next(candidates)
                except StopIteration:
                    break
                except ContactNodeBudget:
                    return budget("node_budget")
                if work["candidate_columns"] == max_columns:
                    return budget("column_budget")
                work["candidate_columns"] += 1
                next_heights = contact_heights(outgoing)
                if next_heights[0] != heights[0]+first-1:
                    work["contact_rejections"] += 1
                    continue
                target = outgoing, following
                if not accepts(target) and not can_continue(next_heights, following):
                    work["next_prefix_rejections"] += 1
                    continue
                if rotation_quotient:
                    target = canonical_frontier(*target)
                    work["rotation_canonicalizations"] += 1
                if target not in indices:
                    if len(frontiers) == max_frontiers:
                        return budget("frontier_budget")
                    indices[target] = len(frontiers)
                    frontiers.append(target)
                    pending.append(target)
                row[indices[target]] += 1
        rows.append(tuple(sorted(row.items())))
    return ContactGraph(period, rotation_quotient, tuple(frontiers), tuple(rows),
                        frozenset(i for i, frontier in enumerate(frontiers)
                                  if accepts(frontier)), work)


if __name__ == "__main__":
    import argparse
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("period", type=int)
    parser.add_argument("--max-frontiers", type=int, default=100000)
    parser.add_argument("--max-columns", type=int, default=3000000)
    parser.add_argument("--max-nodes", type=int, default=10000000)
    args = parser.parse_args()
    result = contact_graph(args.period, max_frontiers=args.max_frontiers,
                           max_columns=args.max_columns, max_nodes=args.max_nodes)
    if isinstance(result, ContactGraph):
        result = result.all_width_summary()
    print(json.dumps(result, indent=2))
