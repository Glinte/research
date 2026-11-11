"""Exact erodible completions of a supplied canonical temporal prefix.

The supplied prefix is obtained by a charged full reference lap. These
are structural completion experiments, not a canonical period counter.
"""

from collections import Counter, deque
from dataclasses import dataclass
import hashlib
import json

from contact_column_coaccess import CoaccessBudget, coaccessible_columns, column_work
from contact_profile_obstruction import productive_motif_column
from periodic_contact_transfer import (ContactGraph, ContactNodeBudget, accepts,
                                       can_continue, canonical_frontier,
                                       contact_columns, contact_heights)
from snaperz import sweep


def canonical_prefix(width, prefix_width, max_sweeps=10000):
    if (type(width) is not int or width < 1 or type(prefix_width) is not int
            or not 1 <= prefix_width <= width
            or type(max_sweeps) is not int or max_sweeps < 1):
        raise ValueError("positive width, valid prefix length, and positive sweep cap required")
    root = current = (width,)+(0,)*(width-1)
    orbit = []
    for _ in range(max_sweeps):
        orbit.append(current)
        current = sweep(current)
        if current == root:
            break
    else:
        return {"status": "reference_budget", "reference_width": width,
                "reference_sweeps": len(orbit),
                "reference_gates": len(orbit)*(width-1)}
    period, cut = len(orbit), prefix_width
    masses = [sum(state[:cut]) for state in orbit]
    flux = tuple(masses[t]-masses[(t+1) % period] for t in range(period))
    required = tuple((orbit[t][cut] if cut < width else 0)
                     if orbit[(t+1) % period][cut-1]+flux[t] == 1 else -1
                     for t in range(period))
    minima = [min(sum(state[:k])-k for state in orbit) for k in range(1, cut+1)]
    assert minima == [0]*cut
    assert tuple(mass-cut for mass in masses) == contact_heights(flux)
    trace = tuple(state[:cut] for state in orbit)
    return {"status": "supplied_prefix", "reference_width": width,
            "prefix_width": cut, "period": period,
            "frontier": (flux, required), "prefix_contact_minima": minima,
            "prefix_trace_sha256": hashlib.sha256(json.dumps(trace).encode()).hexdigest(),
            "reference_sweeps": period, "reference_gates": period*(width-1),
            "reference_stored_cells": period*width,
            "prefix_sum_additions": period*(cut+cut*(cut+1)//2)}


@dataclass
class PrefixCompletionGraph:
    prefix: dict
    transfer: ContactGraph

    def counts(self, max_width):
        cut = self.prefix["prefix_width"]
        if max_width < cut:
            return [0]*(max_width+1)
        suffix = self.transfer.counts(max_width-cut)
        suffix[0] = int(0 in self.transfer.accepting)
        return [0]*cut+suffix

    def summary(self):
        result = self.transfer.all_width_summary()
        result["prefix"] = {k: v for k, v in self.prefix.items() if k != "frontier"}
        if result["status"] == "finite_polynomial":
            suffix = result.pop("coefficients")
            suffix[0] = int(0 in self.transfer.accepting)
            coefficients = [0]*self.prefix["prefix_width"]+suffix
            while len(coefficients) > 1 and coefficients[-1] == 0:
                coefficients.pop()
            result["counts_by_total_width"] = coefficients
            result["maximum_width"] = len(coefficients)-1 if any(coefficients) else None
        return result


def completion_graph(prefix, max_frontiers=20000, max_columns=100000,
                     max_dp_rows=10000000, max_walk_nodes=10000000,
                     generator="coaccess", spatial_pruning=True):
    if prefix.get("status") != "supplied_prefix":
        raise ValueError("a completed canonical prefix is required")
    if generator not in ("coaccess", "walk"):
        raise ValueError("unknown column generator")
    if any(type(cap) is not int or cap < 1 for cap in
           (max_frontiers, max_columns, max_dp_rows, max_walk_nodes)):
        raise ValueError("positive integer budgets required")
    period = prefix["period"]
    initial = canonical_frontier(*prefix["frontier"])
    indices, frontiers = {initial: 0}, [initial]
    pending, rows = deque([initial]), []
    columns_work = (column_work() if generator == "coaccess" else
                    {"temporal_walk_nodes": 0, "terminal_checks": 0})
    work = {"generator": generator, "column_work": columns_work,
            "columns": 0, "rotation_canonicalizations": 0,
            "spatial_pruning": spatial_pruning, "motif_reductions": 0,
            "discarded_profile_count": 0}

    def capped(reason):
        return {"status": reason, "period_divisor": period,
                "prefix": {k: v for k, v in prefix.items() if k != "frontier"},
                "frontiers": len(frontiers), "completed_rows": len(rows),
                "max_frontiers": max_frontiers, "max_columns": max_columns,
                "max_dp_rows": max_dp_rows, "max_walk_nodes": max_walk_nodes,
                "work": work}

    while pending:
        flux, required = pending.popleft()
        row = Counter()
        if can_continue(contact_heights(flux), required):
            reduction = productive_motif_column(flux, required) if spatial_pruning else None
            if reduction is not None:
                work["motif_reductions"] += 1
                work["discarded_profile_count"] += reduction["discarded_columns"]
                columns = iter((reduction["column"],))
            else:
                columns = (coaccessible_columns(period, flux, required, columns_work,
                                                max_dp_rows, max_walk_nodes)
                           if generator == "coaccess" else
                           contact_columns(period, flux, required, columns_work, max_walk_nodes))
            while True:
                try:
                    outgoing, following, first = next(columns)
                except StopIteration:
                    break
                except CoaccessBudget as error:
                    return capped(error.reason)
                except ContactNodeBudget:
                    return capped("walk_budget")
                if work["columns"] == max_columns:
                    return capped("column_budget")
                work["columns"] += 1
                assert contact_heights(outgoing)[0] == contact_heights(flux)[0]+first-1
                target = canonical_frontier(outgoing, following)
                work["rotation_canonicalizations"] += 1
                if target not in indices:
                    if len(frontiers) == max_frontiers:
                        return capped("frontier_budget")
                    indices[target] = len(frontiers)
                    frontiers.append(target)
                    pending.append(target)
                row[indices[target]] += 1
        rows.append(tuple(sorted(row.items())))
    graph = ContactGraph(period, True, tuple(frontiers), tuple(rows),
                         frozenset(i for i, frontier in enumerate(frontiers) if accepts(frontier)),
                         work)
    return PrefixCompletionGraph(prefix, graph)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", type=int)
    parser.add_argument("prefix_width", type=int)
    parser.add_argument("--max-frontiers", type=int, default=20000)
    parser.add_argument("--max-dp-rows", type=int, default=10000000)
    parser.add_argument("--max-walk-nodes", type=int, default=10000000)
    args = parser.parse_args()
    supplied = canonical_prefix(args.width, args.prefix_width)
    if supplied["status"] != "supplied_prefix":
        result = supplied
    else:
        graph = completion_graph(supplied, max_frontiers=args.max_frontiers,
                                 max_dp_rows=args.max_dp_rows,
                                 max_walk_nodes=args.max_walk_nodes)
        result = graph.summary() if isinstance(graph, PrefixCompletionGraph) else graph
    print(json.dumps(result, indent=2))
