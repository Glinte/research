# Round 43: one bounded attempt at a polynomial speedup

The user explicitly relaxed the objective to include a polynomial-factor
improvement over direct simulation and authorized one bounded attempt.
The Round-42 grammar lower bound remains in force; it does not exclude
such an improvement.

## Fixed implementation and experiment

Retain the exact Round-42 constructor and add an optional `--lookup indexed`
mode. Short words use coordinate bitsets: bit j is set precisely when box j
allows the queried coordinate value. Intersecting all coordinates gives the
matching boxes; the highest set bit selects the newest one, exactly matching
the existing reverse-order scan. Fully unconstrained coordinates have a
separate wildcard mask. A fixed aggregate-width heuristic reorders probes
at powers of two in the number of entries, without changing lookup results.

Words of at least 2n-3 sweeps have only one valid Catalan input by the
Round-42 separation theorem. These levels use an ordinary dictionary keyed
by the starting state. The constructor starts at the root and all exact
sweeps preserve the Catalan domain, so that theorem applies to every lookup.
The full guard is still checked for any returned candidate.

No cache policy, word decomposition, observer, or stopping rule is changed.
The linear mode remains available as the historical default. Correctness
tests require both modes to produce identical certificate DAGs, literal
work, and hit counts on the same inputs.

Index operations on Python integers are not constant time. For m boxes at
one short-word level, insertion makes at most n(n+1) bitset updates; a query
uses at most n coordinate probes, each operating on up to m bits. Storage
is at most O(n^2 m) bits, excluding Python overhead. Metrics include posting
updates, coordinate probes, logical posting bits, exact-state entries, and
process peak RSS. These are practical indexing bounds, not a proof of a
polynomial improvement to total counting time.

The prospective cases are even lengths 16,24,32,40 and odd controls 25,41.
Run linear, indexed, and streaming scalar counters three times each in
fresh subprocesses, rotating method order. Each trial has a 5-second internal
time budget, a 7-second external timeout, and a 1-GiB address-space limit.
Both grammar modes use 30,000 rules, 100,000 build requests, 5,000,000 full
guard checks, and 1,000,000 observer entries as caps. Index maintenance is
included in the time and memory budgets; guard-check counts alone do not
represent total lookup work.

The scalar baseline keeps one mutable state and counts a root lap. It replays
half a lap when needed for the midpoint, so all methods return period,
epsilon, and physical pulses. It has O(n) state storage and does not build
an orbit list. Each algorithm is timed after import but through completion;
grammar times include independent certificate reloading and verification.
Successful answers must agree across methods and trials.

Record hits by word length, separating reuse at the original starting state
from reuse at another state. These are construction-work counters over all
doubled horizons, not a disjoint accounting of first-lap coverage. Literal
sweeps and total runtime include any horizon overshoot. A reduced guard count
alone is not a successful polynomial-speedup result.

The run will be reported here without increasing budgets or tuning the index
in response to its results.
