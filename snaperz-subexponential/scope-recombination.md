# Missing recombinations force connections in every exact scope graph

There is now a certificate method for lower-bounding the bags needed by
**every** exact scope layout at a fixed width. It does not depend on
choosing a path, mirror, or fan layout first. The strongest saved bounds
are eight coordinates at n=48 on the full Catalan domain, and six at
n=32,40,48 even when the input is promised erodible and in I_16.

These are finite representation bounds, not an asymptotic lower bound
on counting. A separate [infinite triple obstruction](sparse-triple-obstruction.md)
excludes all static scopes of size at most three at widths 16q.

## The recombination lemma

Write z_i(x)=(x_i,s_i(x)), with s_i the cumulative mass through i.
Partition the physical coordinates into consecutive, nonempty blocks.
Suppose two canonical states a,b agree in every augmented coordinate
outside two nonadjacent blocks U,V. Replace block V of a by block V of
b, obtaining c, and suppose c is noncanonical.

Then every exact canonical representation by static scope predicates
must have a scope touching both U and V.

To prove this, first check that the literal splice has the intended
augmented coordinates. Prefix masses immediately before V agree.
The total mass in V also agrees: use the first outside coordinate after
V, whose occupancy and prefix mass both agree; if V is the last block,
use the fixed total mass n instead. Prefixes within V therefore equal
those of b, and all other prefixes equal those of a. In particular c is
Catalan. Its augmented coordinates come from a outside V and from b
inside V.

If no scope touches both blocks, any scope that touches V can match b
throughout its coordinates, because it misses U and a,b agree elsewhere.
A scope missing V matches a. Every sound predicate on every scope would
therefore accept c, contradicting exactness. The same certificate works
for raw-coordinate predicates, since augmented agreement is stronger.

The argument also works on a promised domain D containing the canonical
orbit, provided the foreign splice c belongs to D. The audit separately
checks erodibility and membership in I_16 before using an edge for that
combined promise. A capped erasure computation supplies no such edge.

## Turn the witnesses into a graph minor

Let G contain the physical coordinate path and a clique on every scope.
This is the graph whose tree decompositions the
[sparse-scope constructor](sparse-scope-filters.md) uses. Contract each
consecutive block along its physical path edges. The resulting graph
contains the block path, and the lemma forces an edge U--V for every
certified splice. Thus the graph H consisting of these path and forced
edges is a minor of every possible exact scope graph G.

Two elementary facts make the lower bound independently checkable:

1. If a graph has a tree decomposition with bags of size at most k,
   it has a vertex of degree at most k-1. Delete leaf bags contained in
   their neighbors. A remaining leaf has a private vertex, whose every
   neighbor must lie in that leaf bag. If only one bag remains, all
   vertices already lie in a set of size at most k.
2. Contracting an edge cannot increase the maximum bag size. Replace
   its endpoints by their contracted vertex in every bag. Their occurrence
   subtrees intersect in a bag covering the edge, so their union remains
   connected. Deletions likewise cannot increase the size.

Therefore a minor of H with minimum degree d certifies k>=d+1 for every
exact scope graph. The saved certificate lists disjoint connected branch
sets in H. Its verifier checks connectivity and the minimum degree of
the quotient graph directly. It does not trust an optimal-treewidth
oracle or claim that the lower bound is sharp.

## Finite evidence, including the promises

The audit uses pairs of consecutive physical coordinates, once starting
at coordinate zero and once after an initial singleton. For each width,
the table reports the larger certified lower bound from those two
partitions; it does not combine edges from incompatible partitions.

| Width | Full Catalan domain | Erodible domain | Erodible and I_16 |
|---:|---:|---:|---:|
| 16 | 4 | 4 | not applicable |
| 20 | 5 | 4 | 4 |
| 24 | 5 | 5 | 4 |
| 27 | 5 | 5 | 5 |
| 32 | 6 | 6 | 6 |
| 34 | 7 | 5 | 5 |
| 40 | 7 | 6 | 6 |
| 44 | 6 | 5 | 5 |
| 46 | 4 | 3 | 3 |
| 48 | 8 | 6 | 6 |

The nonmonotone bounds do not justify a linear-growth conjecture. The
search checks every nonadjacent block pair but saves only its first
foreign splice. If that splice fails a promise, another splice for the
same pair might still satisfy it. The promised graphs are consequently
conservative lower-bound certificates, not complete dependency graphs.

[The saved audit](results/scope-recombination.json) records all 40 graph
profiles at widths 6 through 16 and the larger widths in the table,
with both offsets. Every profile completes its declared graph search.
Each non-path edge retains both positive words, their root phases, the
foreign splice, and its promise classification. Each bound retains its
own edge list and graph-minor certificate.

The reference labels cost 232,979 complete-lap sweeps and 10,128,378
local gates. The graph searches use 101,653,943 charged projection,
pair-comparison, and splice-lookup operations, plus 20,722,714 encoding
cells. These units omit polynomial input validation and certificate
verification and are not advertised as a bit-operation bound.

The audit makes 356 distinct erasure queries, totaling 10,231,117 literal
sweeps and 418,633,595 gates; 28 queries reach their 200,000-sweep cap.
The 310 suspension queries use 85,288 normalization sweeps, 2,981,540
normalization gates, and 74,205 decoding gates. All caps, reference
hashes, constructor work, and eleven source hashes are saved.

## Necessary connections do not construct a sufficient layout

As a learning diagnostic, eliminate vertices of H using a minimum-fill
heuristic, fill each eliminated neighborhood to a clique, and expand
the resulting block bags back to physical coordinates. The resulting
tree decomposition is validated by the existing constructor. Its full
bags become augmented-coordinate scopes.

This produces candidate layouts, not an exactness theorem. At n=16,
offset one gives maximum physical bag size eight. Even the strongest
allowed-value tables, obtained from the entire canonical orbit, admit
492 states instead of the canonical 466. At n=12 both learned layouts
have bag size six and admit 40 and 82 states instead of 34.

Across the 22 profiles at widths 6 through 16, eight supplied-table hulls
are exact and fourteen are strictly larger. Root-seeded closure on those
same learned layouts completes canonically in the eight exact cases,
exceeds the reference period in twelve others, and hits its work cap in
two. The exact runs take one iteration per reference period step in
these cases. Neither the layout nor the threshold is supplied for free:
both use the completed reference orbit in this diagnostic.

The missing construction is still a family of sufficient layouts with
controlled construction cost and k=o(n). The new certificates constrain
any candidate family. They do not prove that the constraints they expose
are sufficient, nor that their minimum possible bag size grows linearly.

```sh
python scope_recombination_audit.py results/scope-recombination.json
python -m unittest test_scope_recombination
```

The six tests include explicit missing rectangles, complete Catalan
relations with no forbidden valid splices, independent canonical edge
checks, known path/cycle/clique minor bounds, layout validation, and caps.
