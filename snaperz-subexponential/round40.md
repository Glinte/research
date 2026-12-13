# Round 40: testing interval-pairing applicability

Status: **[T] the proposed natural orderings require exponentially many
pairings.** No subexponential Snaperz algorithm has been obtained.

For lexicographic order, standard increasing-child ECO order, and their
height-stratified versions, the minimum number of interval-isometry pieces
of the sweep is **Theta(C_n)**, where C_n is the nth Catalan number. This
also forces Omega(C_n) explicit pairings for any two full-domain involutions
I,J with A=JI in these orders. It applies to the proposed reversors without
needing their omitted recursive formula.

This is an all-length obstruction to these encodings. It does not rule out
AHT with a different coordinate system or different orbit generators, nor
does it give a lower bound for the counting problem itself.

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

## 1. Precise orders and efficient ranking

The state domain consists of nonnegative integer tuples x of length n with
sum n and every prefix sum at least its length. Encode x by the Dyck word

    U^(x_1) D U^(x_2) D ... U^(x_n) D.

The orders tested are:

* **Lex:** increasing lexicographic order of x.
* **ECO:** recursively group children by their rightmost-peak-deletion
  parent, listing insertion labels r=0,...,h(parent) increasingly.
* **Height-lex / height-ECO:** increasing final-descent height, followed by
  the corresponding order inside each height class.

**[T] Lex and ECO are the same order.** The successive ECO insertion labels
are exactly the heights immediately before successive up-steps. Deleting
the rightmost peak removes the last up-step and the following down-step,
without changing any earlier up-step height. At the first difference of
two Dyck words, the word taking U instead of D has both the larger
outdegree tuple and the larger next up-step height. Thus the two
lexicographic comparisons agree. The two height-stratified orders agree
as well. This statement concerns the specified increasing-child ECO order,
not every possible ordering of the ECO tree.

`interval_order.py` supplies rank/unrank independently of the dynamics.
For a suffix with s slots and t units remaining, prefix slack is s-t. The
next coordinate ranges from max(0,t-s+1) to t; summing completion counts
gives ranks. To enforce final height h, force coordinate zero when s<h
and a positive coordinate when s=h. There are polynomially many memoized
subproblems, each using O(n)-bit counts. ECO conversion also avoids orbit
traversal. Thus these are admissible efficiently computable coordinates;
their failure is in pairing size, not ranking cost.

## 2. Counting the necessary pieces exactly

For a permutation f of consecutive integer ranks, call the edge (i,i+1)
bad when |f(i+1)-f(i)| is not 1. Write B(f) for their number and P(f) for
the minimum size of a disjoint interval-isometry partition.

**[T] P(f)=B(f)+1.** Each bad edge forces a partition boundary. Conversely,
cutting every bad edge suffices: within an uncut run all differences are
plus or minus one, and their signs cannot change, since a sign change
would repeat an image and contradict injectivity.

The composition argument above therefore yields

    P(JI) <= P(I)+P(J)-1.

### Omitting identity pieces and inverse duplicates does not evade the bound

AHT permits partial pairings, so a full-map partition is more than its
input formally requires. Suppose k pairings, each a restriction of an
involution I, cover every nontrivial I-edge, allowing either orientation
and omitting fixed points. Include their inverses for the purpose of
analysis. Partition the rank interval at all endpoints of their domains
and ranges. There are at most 4k+1 atoms. On a covered atom I agrees with
one of the given isometries; on an uncovered atom it is the identity.
Hence

    P(I) <= 4k+1.

For k_I+k_J=K explicit pairings covering the two involutions,

    P(A) <= 4K+1,       K >= (P(A)-1)/4.

This also handles overlapping pairing domains. It does not cover replacing
the involution edges by different edges that merely generate the same
orbit relation; that is a separate possible construction.

## 3. An idle-boundary prefix lemma

Let p be a Catalan state of length m, q=A_m(p), and suppose q_m=0. For
every nonempty Catalan suffix s,

    A_(m+|s|)(p || s) = q || A_|s|(s).                 (1)

**Proof.** The first m-1 gates give q. The boundary gate acts on (0,s_1)
and fixes it. The remaining gates are exactly the sweep of s.

There are precisely

    C_m - C_(m-1)                                    (2)

such prefixes p. Indeed A_m is bijective. For each fixed pair total the
local gate fixes left coordinate zero and cycles all positive left
coordinates; these possibilities respect the Catalan constraint because
the preceding prefix slack is nonnegative. Thus every gate, and hence
the sweep, permutes the domain. A Catalan state whose last coordinate is
positive must end in 1, with its preceding coordinates in C_(m-1).
Exactly C_(m-1) states have this form; all others end in zero.

For fixed p, the states p||s with s in C_d form a contiguous lex block.
Inside a fixed height stratum they still form a contiguous block, now
with s restricted to that height. The same holds for the image prefix q.
Distinct prefixes give distinct blocks and hence distinct bad edges.

## 4. Lex/ECO lower bound

In C_3, take adjacent lex states

    s=(1,1,1),       t=(1,2,0).

Their images and an intervening state are

    A(s)=(2,0,1) < z=(2,1,0) < A(t)=(3,0,0).

For every prefix counted by (2), p||s and p||t remain adjacent inputs,
whereas q||z lies strictly between their images by (1). Each prefix
therefore gives a different bad edge. For n>=5, put m=n-3 to obtain

    P_lex(A_n) >= 1 + C_(n-3) - C_(n-4).             (3)

The same bound holds in the specified ECO order.

## 5. Height-stratified lower bound

In the height-one stratum of C_4, take adjacent states

    s=(1,2,0,1),     t=(2,0,1,1).

Both images also have height one, and

    A(t)=(1,2,0,1) < z=(2,0,1,1) < A(s)=(3,0,0,1).

Again concatenate every prefix counted by (2). Nonempty suffixes determine
the full state's final height, so both adjacency and the intervening
image stay inside the same height stratum. For n>=6, put m=n-4:

    P_height(A_n) >= 1 + C_(n-4) - C_(n-5).          (4)

This proof also works with the height strata in any order and with lex
order reversed inside any stratum: the witness inputs and outputs all
have height one. Global reversal of the plain lex/ECO order likewise
preserves its obstruction.

## 6. Asymptotic consequence and its scope

Since C_m ~ 4^m/(sqrt(pi) m^(3/2)) and C_(m-1)/C_m tends to 1/4, the
right sides of (3) and (4) are Omega(C_n). The trivial singleton
partition gives P(A_n)<=C_n. Consequently **P(A_n)=Theta(C_n)** in each
specified order. The explicit involution-pairing count is also
Omega(C_n), including the more permissive partial-pairing representation
above. An explicit input of that size already takes exponential time to
construct or read, regardless of AHT's polynomial dependence on its size.

A further useful consequence is robustness to simple reindexing. If a
permutation Q of the original ranks itself has q interval-isometry
pieces, then P(Q^-1)=q and

    P(Q A Q^-1) >= P(A)-2q+2.

Apply the composition bound to A=Q^-1 (Q A Q^-1) Q. Thus a reindexing
with exp(o(n)) interval pieces cannot repair these orders. This does
**not** constrain all polynomial-time rank maps: a cheap coordinate
change can itself have exponentially many interval pieces.

The theorem is on the full Catalan domain. It says nothing comparable
about pairing representations defined only on the canonical orbit, whose
efficient independent domain description would itself need a construction.
It also does not exclude auxiliary-state encodings or a small set of
different generators with the correct root component.

## 7. Verification and reproducibility

[The interval table](results/round40-interval-pieces.csv) records exhaustive full-domain permutation
screens through n=11. They do not traverse the canonical orbit to define
the order or establish the lower bounds.

| n | C_n | Exact lex/ECO pieces | Exact height-stratified pieces |
|---|---:|---:|---:|
| 6 | 132 | 84 | 125 |
| 8 | 1,430 | 858 | 1,319 |
| 10 | 16,796 | 9,724 | 15,157 |
| 11 | 58,786 | 33,592 | 52,597 |

The lex counts happen to equal 2*C_(n-1) for 3<=n<=11. No proof of that
stronger exact formula is claimed or needed for the asymptotic rejection.

The 23 new tests compare rank/unrank with independent enumeration through
n=8; check ECO labels by independently deleting rightmost peaks; compare
the piece formula with all partitions of every size-five permutation;
check composition for every pair of size-four permutations; and verify
every replicated witness for prefix lengths 2 through 7. The proof above,
not these finite tests, supplies the all-length conclusion.

Validation: the complete repository suite passes, **231 tests** (208
existing and 23 new). `git diff --check` is clean.

Reproduce with:

```sh
UV_CACHE_DIR=/tmp/snaperz-uv-cache uv run python interval_order.py --max-n 11
UV_CACHE_DIR=/tmp/snaperz-uv-cache uv run pytest -q
```

## Decision

Reject the proposed lex/ECO and height-stratified encodings. Do not spend
another round implementing AHT on their explicit pairing lists or tuning
their enumeration. The weighted reduction remains valid conditionally,
but its small-input hypothesis is false for these full-domain coordinates.

The reversor formula was not reconstructed: the composition obstruction
settles these encodings for *every* factorization into two involutions,
so recovering that particular formula would not change the conclusion.
Reopening AHT would require a concrete different representation or orbit
generator construction that escapes this theorem. Merely asking for a
better ordering is not yet a new research lead.
