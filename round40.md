# Round 40: testing interval-pairing applicability

Status: in progress. The target is a small explicit AHT pairing input or an
all-length obstruction for the proposed orderings, not a faster enumerator.

## Audit of the external reduction

The AHT weighted output is compressed: an interval of representatives with
one common weight vector represents that many distinct orbits with that
weight. Section 6 explicitly defines this interpretation before Theorem 16.
With nonnegative singleton root-marker weight, exactly one output orbit has
marker coordinate one; its compressed interval necessarily has length one.
Thus the period and midpoint queries in `interval-pairing-proposal.md` do
not require expanding an exponentially long output list.

Source: Agol, Hass, Thurston, *The Computational Complexity of Knot Genus
and Spanning Area*, Section 6, pp. 22–25 (printed numbering),
https://arxiv.org/pdf/math/0205057.

## A necessary condition worth testing first

If two permutations of an integer interval have disjoint isometry
partitions of sizes a and b, their composition has at most a+b-1 pieces.
Start with the first partition and split at preimages of boundaries of the
second. Each of the b-1 boundaries lies inside at most one image interval
of the first permutation, so creates at most one new split.

Consequently an exponential lower bound for the ranked sweep A also
obstructs small full-map partitions of I and J with A=JI. This test does
not depend on recovering the ledger's omitted reversor algorithm.

Next: define the lexicographic and rightmost-peak ECO orders precisely,
test them and their height-stratified variants, then seek a repeated local
rank discontinuity that yields an all-length lower bound.
