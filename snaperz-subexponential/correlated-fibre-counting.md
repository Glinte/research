# Correlated history counts: a conditional barrier beyond linear summaries

**Result:** counting fixed physical fibre completions subject to arbitrary
pairwise exclusions between future hold decisions is exactly independent-set
counting. Under #ETH, this uniform task has no deterministic exp(o(N))-time
algorithm, even with only O(N) exclusions and a constant number involving
each decision. This applies to general nonlinear algorithms, not just
explicit catalogues or separated linear features.

The restriction to *supplied arbitrary exclusions* is essential. This is
not a hardness theorem for the canonical Snaperz pulse count. The reduction
does not show that canonical returns generate these exclusions or that the
dynamics itself evaluates them. It settles a limitation of a proposed
general-purpose history-constraint compiler, with its hypothesis explicit.

There is also a proved tractable regime and an implemented exact counter:
given a variable order with frontier width w, the same conditioned count
takes 2^O(w) poly(N) bit operations. Small factors alone are insufficient;
the connections between their variables matter.

## 1. The physical counting problem

For r>=1, use retained width m=r+2, deleted width k=r and physical width
N=2r+2. For B in {0,1}^r, let c(B) be the composition of r+1 whose
separators are the one bits of B, and define

    X_B = (r+1, c(B), zeros to width 2r+2).

These are all the left-packed Catalan states at width N with head r+1:
the positive tail is an arbitrary composition of r+1. This compactly
specified family has 2^r elements. All its states have the same initial
mass projection (r+1,1,0^r). The
[physical readout proof](fibre-readout-obstruction.md) gives, for 0<=t<r,

    pi_m(A_N^(t+1) X_B) =
      A_m pi_m(A_N^t X_B) if B_t=1,
      P_m pi_m(A_N^t X_B) if B_t=0.

The alternatives differ, so the release indicator R_t(X_B) is unambiguous
and equals B_t. These are r ordinary sweeps of one fixed physical state.

The additional input is a simple graph G on the r time indices. An edge
{i,j} means that holds at both times i and j are forbidden. The required
answer is

    Z(G) = #{X_B : for every {i,j} in E(G),
                       not (R_i(X_B)=0 and R_j(X_B)=0)}.           (1)

The family is specified implicitly, not listed as input. The graph only
defines the acceptance condition; it does not change any physical gate.
Time indices joined by an edge need not be close chronologically.

## 2. Exact reduction and the conditional lower bound

The map B -> X_B is a bijection. By the readout identity, X_B satisfies
all exclusions precisely when {i:B_i=0} is an independent set of G.
Consequently

    Z(G) = number of independent sets of G.                       (2)

This is a parsimonious reduction with physical width 2r+2 and horizon r,
and a description constructible in polynomial time. It does not enumerate
the 2^r witnesses. It is also an equivalence: evaluating the requested
count by an independent-set counter gives exactly (1).

Every instance even has a supplied accepting canonical witness: the
all-one word gives X_B=A_N^(r+1) R_N and has no holds. Thus the counting
obstruction does not require hiding whether any physical completion is
accepted. Knowing one canonical accepting state does not count the others.

The external complexity input is Curticapean's Corollary 4.4: under #ETH,
exact independent-set counting has no subexponential algorithm even on
line graphs of bounded maximum degree. Here #ETH is the assumption that
counting satisfying assignments of 3-CNF formulas requires exponential
time in their variable count. See the author's
[Block Interpolation paper, Corollary 4.4](https://arxiv.org/pdf/1511.02910#page=15).
The assumption and its counting sparsification form are developed in
[Dell et al., Theorem 1.1 and Appendix A](https://arxiv.org/pdf/1206.1775#page=5).

Applying that result to (2), for some fixed degree bound D, no deterministic
algorithm computes every instance of (1) in exp(o(N)) poly(|G|) time unless
#ETH fails. The hard instances can have at most D exclusions per time
index and O(N) exclusions in total. They even inherit the source's line-graph
restriction. No claim that D equals two or three is needed or made.

This conclusion allows arbitrary data structures, nonlinear representations,
feature choices, variable orders, and exact cancellation. Unlike the earlier
[rank bound](fibre-compatibility-rank.md), it is a conditional computational
lower bound, not an unconditional dimension bound. It concerns deterministic
exact algorithms; no approximation or randomized lower bound is inferred.

The pointwise acceptance function is nevertheless the compact product

    product_({i,j} in E(G)) (1-(1-B_i)(1-B_j)).                   (3)

Every factor has degree two, takes values zero or one, and has a fixed
four-entry truth table. On the bounded-degree instances, each bit occurs
in only O(1) factors. The hard operation is summing (3) over hidden words,
not writing the product or evaluating it on a supplied word.

## 3. Exact counting with a certified small frontier

Fix a supplied permutation v_0,...,v_(r-1) of the time indices. After
processing its first t vertices, define the frontier F_t to contain the
processed vertices with at least one unprocessed neighbour. Let

    w = max_t |F_t|.

Use one to mark a hold, complementing the physical release bits. Maintain
a table indexed by these hold assignments to F_t. A table entry counts
all assignments to processed vertices satisfying every exclusion whose
endpoints have both been processed, with the indicated frontier values.

When processing v_t:

1. Try its values zero and one. A one is rejected if any already selected
   neighbour is one. All such neighbours are still in F_t.
2. Remove any processed vertex with no neighbour left in the future.
3. Sum multiplicities of entries that now have the same frontier assignment.

This invariant proves correctness by induction. Initially the empty key
has multiplicity one. At the end the frontier is empty and its multiplicity
is Z(G). There are at most 2^w keys and at most 2r*2^w assignment extensions.
Counts use at most r+1 bits; preprocessing, key operations, and additions
have polynomial bit cost. Thus both construction and evaluation take
2^O(w) poly(N+|E|) bit operations, with no physical sweep replay.

The implementation retains global bit positions in its keys, so a key may
use O(r) bits even when w is small. This polynomial overhead is included
in the stated bound. It verifies the supplied order and measures its
frontier width. It does not assume that a good order can be found for free.
If a state or transition budget expires, it reports an incomplete result
without a guessed count.

Three controls explain the distinction:

* Path exclusions have w=1 in chronological order. Their exact count is
  the Fibonacci number F_(r+2), with F_0=0 and F_1=1.
* A matching joining i to i+s for 0<=i<s has w=s in chronological order,
  and the table actually reaches 2^s entries. Interleaving the matched
  endpoints gives w=1 and count 3^s. A poor order alone proves no hardness.
* An a by b grid has a row-major order of width at most b. Square grids
  therefore admit a 2^O(sqrt(N)) conditioned counter here. Bounded degree
  is compatible with both this tractable case and the conditional hard class.

## 4. Implication for the original research objective

The earlier product compatibility formula showed that linear rank need
not prevent a compact nonlinear representation. It did not show that
arbitrary products remain cheap to sum after variables become correlated.
Equations (1)-(3) make that distinction concrete on actual Catalan
completions, even before the first head reset.

Do not build a general-purpose sparse-factor elimination compiler on the
assumption that constant-size factors or bounded occurrence guarantee
subexponential counting. Under #ETH that guarantee is impossible. A
successor needs a special canonical constraint family: for example, a
proved small frontier or another exploitable algebraic restriction, with
construction and all intermediate costs controlled. The bounded-frontier
counter is a verified sufficient mechanism only when its premise holds.

These externally supplied exclusions have **not** been derived from the
canonical first-return or midpoint conditions. The all-one member is the
known canonical checkpoint; arbitrary X_B membership in the canonical
orbit is not asserted. Moreover all witness excursions have the same
duration r. Hence neither (2) nor #ETH gives a lower bound on p_N or on
the original pulse-count function of N alone. The original goal remains
open, and the conditioned counter is not offered as its replacement.

## 5. Verification

[The implementation](fibre_exclusions.py) includes physical enumeration
for small audits and the separate frontier counter. Eight tests compare
every simple graph through four vertices against literal physical readouts;
check random variable orders independently; verify path, matching, grid,
empty-graph and clique counts; verify the accepting canonical checkpoint;
and enforce explicit budget failures.
The tests establish the reduction's implementation and counter correctness;
the asymptotic conditional bound uses the cited theorem, not these samples.

The [reproducible audit](fibre_exclusions_audit.py) compares all 1,099
simple graphs through five vertices with literal physical completions and
independent bit-mask enumeration. It checks path counts through 1,022
history bits, two orders of the same 32-edge matching, and square-grid
counts against an independent row transfer. Large conditioned counts use
no physical sweep enumeration. All budgets and operation counts are in
[the raw results](results/correlated-fibre-counting.json).

A separate canonical probe in that audit projects the width-14 root lap
to mass 12. Its 120 projected states meet six smaller A-cycles, with
periods 32,34,64,64,95,127. Only those six cycles are explored. This rejects
the tentative one-or-two-cycle shortcut; it supplies no asymptotic growth
law and no general explanation for smaller projections' apparent stability.

```sh
python3 -m unittest -v test_fibre_exclusions.py
python3 fibre_exclusions_audit.py > results/correlated-fibre-counting.json
```
