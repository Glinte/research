# An automatic height bound and exact transfer for any moving critical wave

Let F be inverse time on a ring, and S the left shift. Fix integers
p>=1 and r nonzero. We count the nonconstant labelled words of mass
and width n satisfying

    F^p x = S^(-r) x.                                         (1)

No minimality of the period or the displacement is required. This
extends the [steep-direction catalogue](orbit-lift-waves.md) to
directions allowing exponentially many words, using a count in
place of an explicit list. There is no assumption of a closed
constant-width [through queue](through-queue.md).

**Theorem.** The normalized heights throughout the whole orbit
are bounded by

    B = p-r-1          for r<0,
        max(p,r)-1     for r>0.

The number at width n has a rational generating series, constructible
in exp(O(p+|r|)) bit operations. The [implementation](orbit_lift_transfer.py)
evaluates its nth coefficient modulo any M>=1 in

    exp(O(p+|r|)) poly(log(n+1)+log(M+1))

bit operations, including preprocessing. Exact integer evaluation
uses poly(n) in place of that polynomial. There is a decision in
the same construction cost between a bounded count over all widths
and exponential growth on a subsequence of widths.

When p+|r|=o(n) this is a subexponential counting algorithm for this
ring problem. The zero-displacement case is excluded. In particular
this does not count the canonical period or all rings of a given
temporal period.

## 1. Moving zero cuts

Write H_i(t) for the normalized [parking height](ring-parking.md)
after site i, with time in the F direction. All integer times exist
by (1), and the all-one exceptional row cannot occur. For three
adjacent heights a,b,c the middle update is

    J(a,b,c) = b      if a=b+1,
               a      else if b=c+1,
               b+1    otherwise.

A zero in the new row has a unique parent by this rule. If the
old cell at the same site is empty then the parent is the old zero
there. Otherwise the parent is the old zero one site to the left.
Equivalently the zero moves by zero or one site to the right in F
time. Existence of a zero path through all integer times follows by
tracing back from arbitrarily late times, using the finite periodic
spacetime diagram. In detail the parent map on the finite nonempty
set of zero occurrences modulo both periods has a cycle. Lift that
cycle to integer positions c(t).

First take r=-m<0. At time zero all positions

    c(jp)+jm,        j in the integers,

are zero cuts by (1). Consecutive differences are between m and m+p.
The same is true with any time as origin. Heights descend by at most
one per site, so every height is at most m+p-1. For r>p instead
use c(jp)-jr, with decrements between r-p and r, giving r-1.

For 0<r<p use [rank reflection](orbit-lift-waves.md). The reflected
diagram satisfies (1) with parameters p-r and -r, so has height at
most p-1. Reflection preserves the maximum over the whole diagram.
Indeed the maximum of the site heights equals the maximum particle
depth, since a positive maximum is attained at an occupied cell and
its last particle has that depth. Reflection simply reindexes these
depths. Finally for r=p the reflected diagram has spatial period p,
and hence height at most p-1 by normalization and the descent bound.

## 2. Transfer and normalization

Put L=max(p,r), R=max(p,-r). A vertex holds L+R adjacent heights
between zero and B, with downward steps of at most one. An edge
drops the leftmost height and appends a new one. On the extended
window from i-L to i+R require the p-step update at site i to equal
the old height at i-r. The local rule only needs sites i-p to i+p.
The implementation also rejects intermediate heights exceeding the
bound as soon as the needed sites have been supplied.

A cyclic walk of length n gives a labelled height word with this
relation at every site, even when n<L+R. The converse is unique by
overlap. Restrict to walks containing a zero by subtracting the trace
on the subgraph with strictly positive vertex heights. This selects
one normalization. The induced occupancies are nonnegative by the
slope condition and sum to n. The update J is the raw flux update,
which also holds before normalization. If a trajectory ever became
flat the heights would grow forever, contrary to its translation
relation. Thus all accepted words are nonconstant, and their heights
remain normalized by the parking identity.

A bottom window of length d=L+R+1 is specified by its first height
and d-1 nonnegative occupancies whose sum is at most d-1+B. There
are at most

    (B+1) binom(B+2d-2,d-1)

possibilities. Building and checking edges therefore costs
exp(O(p+|r|)), including the time layers above each window. Let T
and U be the two adjacency matrices. For D_V(z)=det(I-zV), the
width series starting at n=1 is

    -z D_T'(z)/D_T(z) + z D_U'(z)/D_U(z).

The code splits the matrices into strongly connected components
and uses the [same determinant arithmetic](orbit-lift-returns.md)
as the binary return transfer. Matrix dimensions and coefficient
bit sizes are exp(O(p+|r|)). Reduction of binary powers modulo the
reciprocal polynomials works for composite M as well. For exact
output one can take M=4^n since there are fewer than 4^n critical
rows. Direct exact recurrence evaluation also works with polynomial
bit growth in n and the matrix dimensions.

## 3. Bounded counts or exponential growth

Retain only edges inside components containing a cycle. If each
vertex has one successor the graph is a union of cycles. Its traces
are bounded and enumerate only finitely many primitive spatial words.

Otherwise, choose two loops from a common vertex with different first
edges. Take powers to equalize their lengths. Concatenating k loops
in arbitrary order gives 2^k distinct labelled height words starting
at that same vertex. Equal occupancies would imply a constant height
offset, and the shared initial height forces the offset to be zero.
Even when normalization subtracts a positive minimum the occupancy
words therefore stay distinct. All satisfy (1). This proves the
dichotomy and the branching test in the implementation.

Run `python3 -m unittest test_orbit_lift_transfer`. The tests compare
against all critical rings through width seven for small parameters
and the independent steep-direction catalogues, including modular
queries at widths exceeding 10^500.
