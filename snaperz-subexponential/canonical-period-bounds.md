# Certified canonical bounds and an abstraction obstruction

**Outcome:** two sound algorithms for bounds on the original mass=length
problem, with proofs explaining why these particular relaxations do not
give narrow bounds at low cost. The implementation preserves canonical
initial conditions and the exact gate order. It does not estimate an
unobserved period or replace the prescribed schedule by unordered events.

The original exact subexponential counting objective remains open.

## 1. Exact one-step prefix abstraction

Fix the physical length n and retain its first k coordinates, 1<=k<=n.
An abstract state is an admissible prefix P. Its outgoing edges are

\[
P\longrightarrow (A_n x)_{[0,k)}
\quad\text{for all Catalan completions }x\text{ of }P.
\]

These edges are computed exactly, without enumerating the completions.
First apply the internal k-cell sweep to P. Let c be the last carry.
When k<n, the next gate uses c and the first hidden occupancy b:

- c=0: the observed carry stays zero, independently of b.
- c>=2: the observed carry becomes c-1, independently of b.
- c=1: the observed carry becomes b+1.

Writing s=sum P, the feasible b range is
max(0,k+1-s)<=b<=n-s. If there is only one hidden cell, b must equal n-s.
Every value in the stated range has a Catalan completion: the remaining
mass can be placed in the first remaining cell, with zeros afterward.
For k=n the transition is the original sweep.

The abstraction permits a different hidden completion at each step.
Consequently an abstract cycle can be spurious, despite every individual
edge being realizable.

### Lower bound

The root prefix (n,0,...,0) has exactly one full completion, the root.
Every actual root lap projects to an abstract root walk. Therefore the
shortest positive abstract root cycle is a lower bound on the actual
primitive period p_n. Breadth-first search computes it.

The elementary lower bound is now p_n>=2n-2 for n>=2. After n-1
sweeps the state is all ones, and its rightmost unit needs at least
n-1 more sweeps to reach the root because a sweep moves a unit left by
at most one cell. For n=1,2 the periods are 1,2. The older saved audit
used the weaker p_n>=n+1 bound for n>=3.

The [prefix-flow follow-up](prefix-flow-obstruction.md) constructs an
abstract return of length n+p_(k+1)-(k+1), even when all edge witnesses
are erodible. Thus the shortest abstract return is provably wrong for
every sufficiently large n at each fixed k. Retaining all but two
leading cells still fails at infinitely many widths. This strengthens
the limitation below from a loose upper bound to an explicit spurious
minimum-flow return.

### Upper bound

Let S be the set of prefixes reachable from the root after graph closure.
Every state on the canonical orbit has a prefix in S. Thus

\[
p_n\le U_k(n):=\sum_{P\in S}\#\{\text{Catalan completions of }P\}.
\]

For a prefix of length k, mass s and height h=s-k, put l=n-k.
Its completion count is the ballot-triangle number

\[
B(l,h)=\frac{h+1}{l+1}\binom{2l-h}{l},
\qquad 0\le h\le l.
\]

This formula follows from the Catalan-prefix recurrence
B(l,h)=sum_a B(l-1,h+a-1), with nonnegative resulting height and
remaining total mass l-h; B(0,0)=1. Invalid prefixes have zero completions.

There are at most (n+1)^k abstract states and at most n+1 outgoing
edges each. For fixed k, both bounds take polynomially many bit operations
in n. They may be much weaker than the true period.

A node or edge budget expiring does not prove closure. In that case the
implementation falls back to the Catalan state-count upper bound C_n.
An already found shortest abstract return remains a valid lower bound.
Bounds from several prefix widths combine by taking the largest lower
and smallest upper value.

The physical pulse formula gives the sound interval

\[
\text{lower}-n+1\le T_n\le2\,\text{upper}-n+1.
\]

Equality of the period bounds alone does not determine the midpoint bit.

## 2. A proved limitation of sublinear prefix information

The failure is not just an unfavorable benchmark.

**Checkpoint identity.** For every n,

\[
A_n^n R_n=(2,0,2,0,\ldots),
\]

with a final 1 when n is odd.

**Proof.** The n=1,2 cases are direct. For n>=3, the weighted first-return
identity at the root gives

\[
A_n^nR_n=(2,0,A_{n-2}J_{n-2}^{n-2}(0,\ldots,0)).
\]

The injection formula gives J_l^l(0,...,0)=(1,...,1). Sweeping an all-one
word gives alternating 2,0, with a final 1 in odd length. This proves
the claim.

For k<n, the first k coordinates of this checkpoint have height zero
when k is even and height one when k is odd. In both cases their number
of Catalan completions is exactly C_(n-k), since
B(l,0)=B(l,1)=C_l for l>=1.

**Proposition.** Every closed exact-prefix abstraction used above satisfies

\[
\boxed{U_k(n)\ge C_{n-k}.}
\]

Its reported lower bound is at most max(2n-2,(n+1)^k). Consequently, if

\[
k=o(n/\log n),
\]

the gap between these upper and lower bounds obeys

\[
\boxed{\log U_k(n)-\log(\text{lower})
       \ge n\log4-o(n).}
\]

**Proof.** The reachable set S must contain the alternating checkpoint's
prefix, so its whole completion fiber is counted in U_k. A shortest
abstract root cycle has no repeated internal vertices, hence length at
most the number of abstract states; the additional elementary lower
bound is only linear in n. Combining the Catalan asymptotic
log C_m=m log4-O(log m) with k log(n+1)=o(n) gives the gap.

Thus these polynomial-size prefix abstractions cannot obtain the proposed
o(n) uncertainty in log p_n. Retaining more prefix coordinates can tighten
the bounds, but eventually approaches the cost of preserving the orbit.
The proposition does not exclude arithmetic representations, other
abstractions, or nonlocal invariants.

Adding only flow-balance constraints cannot repair the upper bound:
the set of all full states with prefix in S is forward invariant.
Since A_n is a permutation, it is a union of full cycles. Its complete
transition histogram already satisfies balance and visits the unique
root once. Distinguishing its root cycle requires more information.

## 3. Variant: exclude short cycles exactly

The parallel short-cycle branch supplies exact numbers

\[
F_n(t)=\#\{x\in\mathcal C_n:A_n^t x=x\}.
\]

Let E_n(t) count states of primitive period t. Divisor subtraction gives

\[
E_n(t)=F_n(t)-\sum_{\substack{d\mid t\\d<t}}E_n(d).
\]

For B<=n and n>=3, none of these cycles can contain the root, because
p_n>n. Therefore

\[
\boxed{p_n\le C_n-\sum_{t=1}^{B}E_n(t).}
\]

This is a genuine certified consequence of counting all short cycles.
It preserves the original instance and needs no root-orbit enumeration.

It also has a limitation. The [short-cycle proof](short-cycle-counting.md)
shows that a state of period dividing t has every occupancy at most t.
Hence

\[
F_n(t)\le[z^n](1+z+\cdots+z^t)^n
       \le(4-2^{1-t})^n,
\]

by evaluating the polynomial at z=1/2. For fixed B,

\[
\sum_{t\le B}E_n(t)
\le B(4-2^{1-B})^n=o(C_n).
\]

Thus fixed-cutoff short-cycle exclusion cannot reduce the upper bound's
exponential base 4. Increasing B substantially changes the transfer
construction cost and needs a new complexity argument.

## 4. Audit and scope

[Code](canonical_period_bounds.py),
[audit](canonical_bounds_audit.py),
[91 raw records](results/canonical-period-bounds.jsonl).

Prefix widths 1,2,3,4,6,8,12,16,24,32 were tested when admissible, at
lengths 5,8,12,17,24,31,35,50,100,250. Each abstraction had a 100,000-node
and 1,000,000-edge budget: 60 closed and 23 hit the node limit.
These are historical measurements predating the strengthened elementary
lower bound 2n-2. The lower-bound column below records those original
outputs; the current implementation additionally takes max with 2n-2.

The first version, retaining one or two coordinates, left the upper bound
equal to C_n. The wider-prefix variant reduced it, sometimes substantially,
but did not produce narrow bounds at growing length:

| n | Prefix width | Lower bound | Upper bound / C_n | Bits removed from upper bound |
|---:|---:|---:|---:|---:|
| 24 | 8 | 46 | 0.003354 | 8.22 |
| 50 | 8 | 72 | 0.002572 | 8.60 |
| 100 | 8 | 122 | 0.002303 | 8.76 |
| 250 | 8 | 272 | 0.002162 | 8.85 |

Combining every tested width raises the lower bound at n=250 to 700,
but still leaves about 468.9 bits of uncertainty in the period. These
figures are exact integer bounds; displayed ratios and logarithms are
rounded summaries.

At small lengths a nearly full prefix can recover the exact period.
For example, a 24-cell prefix at n=24 returns 942 and visits 942 abstract
states. That case is ordinary orbit enumeration and supplies no speedup.

The short-cycle variant uses cutoffs through B=5 at lengths through 500.
At n=100 the removed fraction is about 2^(-78.8); at n=500 it is about
2^(-394.7), consistent with the proved asymptotic limitation.

## 5. Verification

The 34 focused tests check exact one-step abstract edges and completion
counts against every Catalan state through n=8; bound validity and
monotonicity under prefix refinement through n=9; sound budget behavior;
literal fixed-point counts; and the alternating checkpoint identity and
its completion fibers through n=101.

The audit also uses the separately tested short-cycle transfer algorithm.
No external solver or guessed counting oracle is used.

A separate mathematical review found no error in the checkpoint,
completion formula, gap proposition, or budget handling. An additional
1,500 randomized node/edge-budget checks at lengths 1 through 15 all
contained the literal canonical period in the returned interval.

Run:

```sh
.venv/bin/python -m pytest -q test_canonical_period_bounds.py
.venv/bin/python canonical_bounds_audit.py
```

**Decision:** do not expand these particular prefix or fixed-short-cycle
bound hierarchies merely to obtain tighter constants. A useful successor
needs a nonlocal constraint that eliminates most of the alternating
checkpoint's possible suffixes while remaining cheap to compute.
