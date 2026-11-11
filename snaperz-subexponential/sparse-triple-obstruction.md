# Every sound static augmented-coordinate triple has a shared false positive

**Theorem.** For every q>=1, at width n=16q there is a noncanonical
Catalan state Y_q that passes every sound static predicate depending on
at most three coordinates

    z_i(x) = (x_i, s_i(x)),       s_i(x)=sum_(j=0)^i x_j.          (1)

The positions can be arbitrarily far apart. The predicates may be
nonlinear and depend on n and the positions. Even the intersection of
all such predicates fails to recognize the canonical orbit. Random
selection, ordering, or repetition of these individually sound static
tests cannot reject Y_q.

This strengthens the [pair obstruction](sparse-pair-obstruction.md).
It does not settle subexponential counting: Y_q is nonerodible and,
for q>1, outside the sixteen-zero suspension. Four-coordinate tests,
other global features, and joint temporal tests are outside this theorem.

## A different quiet cycle supplies the seed

Let

    C = (3,1,0,0, 3,1,0,0, 3,1,0,2, 0,2,0,0).                (2)

Literal application of the specified pair gates gives a primitive
34-cycle C_t=A_16^t C with the following finite certificate:

* Every C_t is Catalan and has terminal coordinate zero.
* The maximum first coordinate on the cycle is twelve.
* Every phase satisfies the existing root-color restrictions chi=eta=0.

This is a different 34-cycle from the seed used for the earlier pair
theorem. Its penultimate coordinate is sometimes one, so the earlier
two-terminal-zero condition must not be copied here. Only terminal zero
is needed for the repetition argument.

Let B_t=A_16^t(1,...,1), for 0<=t<=435. The certificate verifies that

    (B_t)_15=0,       1<=t<=435.                               (3)

For every multiset 0<=a<=b<=c<16 it gives a phase t(a,b,c) such that

    z_a(C)=z_a(B_t),  z_b(C)=z_b(B_t),  z_c(C)=z_c(B_t).         (4)

There are binomial(18,3)=816 such matches, including repeated residues.
The largest selected phase is 432. Repeated residues matter when two
different positions at width 16q occupy the same position in their
respective blocks.

[The complete certificate](results/sparse-triple-obstruction.json)
contains all 34 quiet states, the 436 canonical-history states, and all
816 matching phases. Its generator uses 469 sweeps, 7,035 local gate
evaluations, and 29,084 candidate triple comparisons. Each comparison
checks at most three pairs of integers. These are finite exact checks,
not a statistical assertion about unseen triples.

## Why the canonical matches repeat to every width 16q

If the internal sweep of a balanced block ends in zero, the following
cross-block gate has left occupancy zero and does nothing. The next
block therefore starts with its original first coordinate. Induction
over the blocks shows that the full sweep is the concatenation of the
internal sweeps whenever each internal result ends in zero.

Equation (3) consequently proves

    A_(16q)^t (1,...,1) = B_t || ... || B_t,  0<=t<=435.         (5)

The initial all-ones word is canonical: it is A_(16q)^(16q-1) R_(16q).
Thus every repeated word on the right of (5) is a canonical state.

Set Y_q=C||...||C. A position i=16u+a has augmented coordinate

    z_i(Y_q) = (C_a, 16u+s_a(C)).                              (6)

Take any three positions, reduce them modulo sixteen, sort the
residues, and select the matching phase from (4). Equation (5), together
with the fixed offsets 16u in (6), gives a canonical state matching
Y_q at all three selected augmented coordinates. One- and two-position
queries are covered by repeating residues in the certificate.

Every sound predicate on those coordinates accepts the matching
canonical state and therefore accepts Y_q. Since this holds separately
for every scope, their full conjunction accepts Y_q. No independence
assumption or estimate of average false-positive probability is involved.

## Why the repeated state is foreign

Every output in the quiet cycle ends in zero. The same inactive-boundary
argument gives

    A_(16q)^t Y_q = C_(t mod 34) || ... || C_(t mod 34)          (7)

for all t>=0. Its first coordinate is at most twelve, while R_(16q)
has first coordinate 16q. It never reaches the root and is noncanonical.
Balanced Catalan blocks concatenate to a Catalan word, so Y_q is in the
required ambient domain.

Equation (7) also proves the limitations. No terminal-one deletion ever
occurs, so the erasure core is all 16q cells. Above width sixteen the
orbit cannot reach the I_16 section, which requires first coordinate
at least seventeen. The root-color conditions still hold because they
depend on the first four coordinates, unchanged from the base cycle.

## Consequences for the filter direction

This theorem excludes conjunctions of arbitrary raw-coordinate triples,
prefix-mass triples, and their joint occupancy/mass versions. In
particular, adding all distant triples to the earlier pair family is
insufficient on the full Catalan domain. It also covers predicates of
two adjacent interval masses, since those use at most three prefix sums.

The theorem concerns the total coordinates used by each predicate.
A single predicate that aggregates information from many triples is
a higher-arity predicate and is not excluded. Nor is a test that evolves
the input and jointly inspects several resulting observations.

For the [sparse-scope constructor](sparse-scope-filters.md), bags of size
at most three cannot supply exact canonical representations at widths
16q. This is not a growing lower bound on bag size: k=o(n) with larger
scopes remains a possible sufficient representation target. The
[recombination certificates](scope-recombination.md) give separate finite
lower bounds applying to every layout, including inside E intersect I_16.

## Discovery and reproduction

The seed was found by constructing the all-triple hull of B_0,...,B_435.
A prefix search assigns occupancy and prefix mass together. For each
assigned position it intersects the matching-phase bitsets of every
pair and triple involving that position. Prefix-mass consistency and
the supplied coordinate labels enforce the Catalan conditions.

The complete search visits 3,214 prefix nodes and accepts 440 words:
the supplied 436 history states and four additional words. The result
records 38,197 pair and 207,409 triple intersections on bitsets of width
436. The quiet seed (2) is one of those four additional words. The other
three are not needed in the proof, and being outside the supplied
history alone is not used as a certificate of noncanonicity.

This search reads a supplied finite history. Its general cost is not
proved subexponential; its cap returns an incomplete result rather than
claiming an exact hull. The all-n obstruction uses the checked seed and
the algebraic lifting argument, not an extrapolation of the search.

```sh
python sparse_triple_obstruction.py results/sparse-triple-obstruction.json
python -m unittest test_sparse_triple_obstruction
```

The five tests verify all base matches, literal canonical repetition and
every triple at q=1,2,3,7, quiet-cycle repetition through q=17, the
suspension exclusion, and the search against exhaustive small domains.
The saved certificate records hashes of its six direct source files.
