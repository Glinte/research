# Exact seven-cell periods or first-corner passages

The subsequent [threshold-eighteen extension](seven-boundary-threshold.md)
enlarges this theorem's domain using `bound=18`. This document records
the threshold-64 construction, which remains the API default.
The [corner-continuation counter](seven-boundary-corners.md) uses this
first-corner interface to close additional cycles through certified
outgoing corner rules.

For Q(b,a,c)=(1,1,b,1,a,c,1), with b>=1 and at least two parameters
at least 64, there is now an exact algorithm, polynomial in log(M+2),
M=b+a+c+4, that returns one of:

* the primitive ordinary period, when its Q orbit never has two small
  parameters;
* the first ordinary time at which it reaches a Q state with at least
  two parameters below 64, together with that endpoint.

The latter states are called corners. Both answers include terminal-one,
head-one, Q and Sigma visit counts, where

    Sigma={Q(b,a,c): b>=1 and min(b,a,c)<64}.

Terminal-one visits count sweep pre-states; the return counts count
arrivals, including the final checkpoint. The counter includes its
native interval-map construction cost. It does not enumerate the orbit
or the states in its potentially enormous intervals.

Code: [counter and interval model](seven_boundary_interval.py).

This is a complete counter on the promise that the orbit avoids corners,
and a complete first-corner counter on every other source in the stated
domain. It stops at a corner rather than claiming its remaining period.
Corner outgoing returns and the growing-width canonical problem remain
open.

## 1. Construct a closed collection of charts

The [first-Sigma compiler](seven-boundary-section.md) supplies exact
weighted interval maps from every Sigma state with two large parameters.
At fixed mass there are at most 22920 source charts, using modulus 120.
Each raw chart has at most 600 return pieces, with clock degree at most
three. The first return may target another such chart or a corner.

Starting with the query's chart, compile its entire interval, add every
target chart to a worklist, and continue until all chart targets have
been compiled. Corner targets become singleton stopping vertices.
Only chart identifiers, not individual orbit states, are explored.

The worklist produces a forward-closed set of whole charts. It can
include states on other orbits, which must not be added to the answer.
The component calculation below selects the actual orbit of the query.

Target coordinates are split at the small/large threshold before export.
Each non-singleton piece has target rank of the form +x+d or -x+d.
Corner targets necessarily come from singleton source pieces, by
injectivity of the first-return map. The constructor verifies the entire
source interval partition, all target chart bounds, and disjointness of
all image intervals. The resulting finite graph is an injective partial
permutation: chart states have one outgoing edge and corners have none.

Clock and visit-count polynomials are attached to source vertices. A
corner has zero outgoing clock and carries two extra constant weights:
one endpoint marker and its unique rank. Rational denominators are
cleared exactly before invoking the integer-polynomial interval counter.

## 2. A stopped-orbit component lemma

Let f be an injective partial permutation of a finite set, with source
vertex weights w(x). Suppose every nonterminal vertex has an outgoing
edge. To count the forward path from a nonterminal root r:

1. Delete the edge entering r, if it exists.
2. Sum vertex weights on r's undirected component.

Because indegree and outdegree are at most one, the component is exactly
the forward path from r to a terminal, or the original directed cycle
through r with its closing edge removed. In the cycle case, the weight
of the last vertex is retained. That weight describes its original
outgoing return to r, so the sum counts a complete cycle.

In the terminal case, deleting the incoming edge excludes all states
preceding r. Failing to delete it can produce the right endpoint but an
incorrectly large elapsed time. A dedicated test checks that distinction.

Applied to interval maps, deleting the incoming edge requires cutting
at most one source point from an interval pairing. The source polynomial
weight is retained. The existing [polynomial-weight component counter](polynomial-interval-orbits.md)
then computes the marked component sum without expanding its vertices.

The two corner weights identify the result. Marker sum zero means a
cycle; marker sum one gives the unique first corner and its rank. More
than one terminal marker is rejected as an inconsistent construction.

## 3. Ordinary minimality and bulk sources

Each graph edge is a positive first Sigma return. An earlier ordinary
return to a Sigma root would itself be a Sigma visit, so it would
contradict the primitive cycle in the partial permutation. Thus the
summed cycle clock is the primitive ordinary period.

Similarly, every corner lies in Sigma. A corner could not have been
visited inside a first-Sigma edge, and the component path ends at its
first corner vertex. The resulting endpoint and time are an ordinary
first passage, not just a macro-endpoint occurrence.

For a source with three large parameters, first use the proved bulk
counter. It either counts a closed bulk cycle directly or reaches Sigma.
If that entrance is a corner, stop. Otherwise construct the interval
model there. A first-corner answer receives the entrance clock/counts.
A cycle answer already gives a full period of the same ordinary orbit,
so the entrance is not added. Adding it would count part of the period
twice. The original source is used as the returned cycle endpoint.

## 4. Construction and bit cost

At most 22920 chart identifiers can be discovered. At fixed mass there
are at most 3*64^2 corner states: choose two bounded coordinates and
recover the third from the mass. Target refinement splits each raw
interval into at most eight pieces. Thus the complete graph has a fixed
bound on its number of interval pieces and markers, independent of M.

Every chart has O(M) vertices, so the virtual interval size is O(M),
even though the algorithm stores only its binary endpoints. All maps
are integer interval isometries, the clock degree is at most three,
and coefficient bit lengths are O(log(M+2)). Clearing denominators
preserves a polynomial bit bound. The native construction and the
polynomial-weight interval algorithm therefore have total bit cost
polynomial in log(M+2).

The implementation has an optional explicit chart cap for diagnostics.
Exceeding it raises without returning a count. The theorem and default
algorithm use the mass-independent chart bound, not a query-dependent
simulation cutoff.

A separate elementary bound follows: the counted ordinary period or
first-corner passage is O(M^4). There are O(M) distinct Sigma states on
such a path or cycle, and each first-Sigma clock is O(M^3). A bulk
entrance also costs O(M^3). This is a fixed-width bound, not a bound
on canonical p_n as width n grows.

## 5. Verification and examples

Five tests pass, including independent ordinary dynamics, a direct
directed-graph walk, the incoming-edge cut, binary closed families, bulk
entrance handling, and explicit cap rejection. The
[audit](results/seven-boundary-interval.json) checks:

* 15 ordinary replays: ten complete cycles and five first-corner passages,
  over 1354782 sweeps and 8128692 local gates;
* nine larger cases against independent numerical iteration of positive
  Q returns and a separate explicit walk on the interval graph;
* every one of the 1276 admissible sources at mass 160: 378 cycle answers
  and 898 first-corner answers, with 301 distinct corner targets;
* four binary closed-family controls using previously proved formulas,
  including sources initially in the bulk and periods of 2703 bits.

Twenty-three source hashes record the implementation.

For Q(5001,3,4992), the first corner is Q(9924,11,61), after 3449
Sigma visits and 104953796313 ordinary sweeps. The model uses 84 charts
and 89 interval-reduction rounds. Both the numerical Q walk and the
explicit interval walk agree.

Replacing the first and last free parameters by

    5001+120*2^1000,       4992+120*2^1000

still uses 84 charts and 89 rounds. Its Sigma visit count has 1007 bits,
and its ordinary clock has 3021 bits. A separate one-step phase-transport
check verifies endpoint and weight consistency. That check is not an
independent replay of the enormous orbit; correctness rests on the
proved native maps and component-counting algorithm.

## 6. Remaining work

The interval component interface is now implemented. The missing part
of a complete seven-cell solver is the corner return construction: one
parameter can be arbitrarily large while the other two are below 64.
At fixed mass only finitely many corners exist, but that fact alone
does not bound the work of computing their outgoing passages.

The new counter isolates those passages precisely and supplies their
entry endpoints and accumulated weights. The next target is a return
algorithm for the actual corner families it reaches, or a broader
section that handles their long non-Q computations more directly.
Even a completed width-seven solver would require a controlled
growing-width construction before it solves the canonical exp(o(n)) goal.

```sh
python seven_boundary_interval_audit.py
python -m unittest test_seven_boundary_interval -q
```
