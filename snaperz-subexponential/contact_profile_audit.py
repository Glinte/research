"""Reproduce the local-degree obstruction and symbolic completion controls."""

import hashlib
import json
from pathlib import Path

from contact_column_coaccess import count_contact_columns
from contact_prefix_completion import PrefixCompletionGraph, canonical_prefix, completion_graph
from contact_profile_obstruction import (first_row_lower_bound, motif_degree,
                                         motif_frontier, productive_motif_column)
from periodic_contact_transfer import canonical_frontier


def audit():
    references, degrees, completions = {}, [], []
    for width, cut in ((3, 1), (4, 2), (5, 1), (6, 1), (18, 17), (20, 17), (20, 18)):
        prefix = canonical_prefix(width, cut)
        assert prefix["status"] == "supplied_prefix"
        references[width, cut] = prefix
        graph = completion_graph(prefix)
        assert isinstance(graph, PrefixCompletionGraph)
        completions.append(graph.summary())
        if width in (18, 20):
            frontier = canonical_frontier(*prefix["frontier"])
            count = count_contact_columns(prefix["period"], *frontier)
            assert count["status"] == "complete"
            degrees.append({"reference_width": width, "prefix_width": cut, **count})
    frontier = canonical_frontier(*references[20, 18]["frontier"])
    delays = (32,)+(0,)*72
    assert frontier == motif_frontier(delays)
    reduction = productive_motif_column(*frontier)
    assert reduction["local_columns"] == 2**73-1

    supplied = references[20, 17]
    old_walk = completion_graph(supplied, generator="walk", spatial_pruning=False,
                                max_walk_nodes=300000)
    coaccess = completion_graph(supplied, spatial_pruning=False)
    assert isinstance(old_walk, dict) and old_walk["status"] == "walk_budget"
    assert isinstance(coaccess, dict) and coaccess["status"] == "frontier_budget"

    here = Path(__file__).resolve().parent
    names = ("contact_column_coaccess.py", "contact_prefix_completion.py",
             "contact_profile_obstruction.py", "contact_profile_audit.py",
             "periodic_contact_transfer.py", "snaperz.py", "root_terminal_observation.py")
    return {
        "description": "Explicit local-profile lower bounds and exact symbolic spatial pruning",
        "prefix_completions": completions,
        "exact_local_degrees": degrees,
        "unpruned_period_470_controls": {"old_walk": old_walk, "coaccess": coaccess},
        "canonical_period_470_motif": motif_degree(delays),
        "uniform_first_row_bounds": [first_row_lower_bound(t) for t in (6, 10, 20, 50, 100, 470)],
        "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                          for name in names},
        "limitations": [
            "Forward-profile lower bounds do not apply to globally pruned or symbolic representations",
            "Locally admissible profiles need not extend to complete erodible states",
            "Canonical reference laps are charged and supplied in full",
            "The symbolic completion rule covers the proved motif family, not every canonical length",
            "No subexponential canonical counting algorithm is established",
        ],
    }


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")
