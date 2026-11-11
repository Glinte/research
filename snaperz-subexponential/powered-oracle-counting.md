# Fast powers and exact membership do not suffice for generic orbit counting

This result concerns **classical algorithms that must work uniformly for
a family of oracle permutations**. It does not prove a lower bound for
the particular, explicitly defined Snaperz sweep. That distinction is
essential: a Snaperz-specific formula could use information absent from
this oracle interface.

**Result.** On a Catalan state universe, a generic exact root-period
counter still needs exp(Omega(n)) queries in the worst case even when
given unit-cost access to arbitrary binary-exponent powers and exact
root-orbit membership. The hard family can agree with the actual Snaperz
sweep throughout its known short forward and backward root cones.
The bound allows randomization, unrestricted computation between queries,
and sound filters with false positives. It uses no ETH assumption.

The consequence for construction is narrower than a Snaperz lower bound:
a fast A^t evaluator or membership test alone does not automatically
complete a generic classical counting algorithm. A useful proposal must
also explain how it discovers the primitive period, or supply a stronger
query such as a first-hit flag or a usable period multiple.

## 1. The existing powered-oracle lower bound

Use [Cleve, *The query complexity of order-finding*, Theorem 2 and
Section 3](https://arxiv.org/pdf/quant-ph/9911124) as the base theorem.
For a permutation of N=2^d labels and m-bit nonnegative exponents,
m>=d, classical randomized order finding requires

    Omega(N^(1/3)/sqrt(m)) powered queries.                (1)

Its distributional proof, for d divisible by three, chooses a prime r
in (N-N^(2/3),N] and two randomly labelled cycles of lengths r and N-r.
The designated label belongs to the long cycle with probability at least
1-N^(-1/3). The distributional bound holds at any fixed positive success
probability. The theorem already permits queries from arbitrary labels,
not only from previously observed points on the root orbit.

The base theorem is not new here. The following coupling adds membership
queries, and the subsequent conjugacy preserves explicit Catalan root
cones without disclosing the unknown period.

## 2. Exact membership adds only a rare-event channel on this distribution

Give the algorithm an additional oracle

    M(y) = [y is on the designated root cycle].

Suppose at most Q total power/membership queries are made. Simulate it
using only power queries by answering every membership request with one.
Couple the real and simulated runs using the same permutation and random
coins. Until the first incorrect membership answer their transcripts agree.

Condition on a particular r and on the root being in the long cycle.
Every power response to a label in that cycle stays in that cycle. A
previously exposed label is therefore safe as long as no small-cycle
label has been queried. The remaining unexposed labels are exchangeable:
after conditioning on the entire transcript, permuting their names does
not change any revealed power relation. This remains true when the next
name is selected adaptively by an arbitrary calculation on that transcript.

There are at most N^(2/3) small-cycle labels and at most 2Q+1 exposed
labels. Each first query at an unexposed name therefore hits the small
cycle with conditional probability at most

    N^(2/3)/(N-2Q-1).

There are at most Q such first queries. Including the chance that the
root itself is short gives the conservative disagreement bound

    delta <= N^(-1/3) + Q*N^(2/3)/(N-2Q-1),              (2)

when the denominator is positive; otherwise use the trivial bound one.
We count fresh inputs to power queries as well as membership queries, so
the bound also covers the possibility of learning a small cycle first
through a power query.

For Q=o(N^(1/3)/sqrt(m)), delta=o(1), while the simulator makes at most
Q actual power queries. A uniformly successful augmented algorithm would
therefore contradict the distributional form of (1). This proves the
same asymptotic lower bound with exact membership available.

This is a bounded-error query bound for an exact output value, not a
lower bound on approximate orbit size. It also bounds the worst-case
expected query count of an always-correct randomized algorithm: truncating
at three times a uniform expectation bound gives a bounded-error procedure.

The argument permits arbitrary sound Boolean filter oracles as well:
every filter must answer one on the root cycle, while its answers outside
that cycle may be arbitrary. Simulate their answers by one too. Extra
information appears only after a small-cycle name has been queried,
already covered by (2). A query may even return an entire vector of
such filter answers. This covers false positives, not arbitrary false
negatives or extra numerical features that vary along the root orbit.

Any preprocessing, model training, or filter construction that learns
about the unknown permutation through queries is included in Q. An
externally supplied description containing permutation-dependent advice
is a different model; the period itself could be written in that advice.

## 3. Preserve the actual short Snaperz root cone

Let h=n-2 and list the known states

    c_t = A_n^(t-h) R_n,        0<=t<=2h.                 (3)

These 2n-3 states are distinct. For 0<=s<=n-2 the forward state is
(n-s,1^s,0^(n-s-1)); the backward state is U_s||R_(n-s).
Different absolute times have different last occupied positions.
At the same nonzero absolute time, the forward last occupancy is one
and the backward last occupancy is n-s>=2. Both cones are constructed
with O(n) ordinary/inverse sweeps and polynomial bookkeeping.

On an oracle permutation pi, first query

    z_t = pi^t(y_0),             0<=t<=2h.                (4)

Only 2h powered queries are needed, since z_0 is supplied. On the hard
distribution, all z_t are distinct whenever y_0 is in the long cycle
and N is sufficiently large. Choose a computable relabelling sigma
with sigma(z_t)=t. Complete this partial bijection to a permutation
on its domain/image union, which has at most 2(2h+1) elements, and use
the identity outside that union. No cycle traversal is involved.

Independently choose Catalan names beta(t)=c_t for t=0,...,2h.
Extend these prescribed names by the same finite-permutation construction
on lexicographic Catalan ranks. Catalan ranking and unranking use
polynomial-size completion tables, so beta and its inverse are computable
in polynomial time; neither enumerates the Catalan domain.

Conjugate pi by beta composed with sigma. The distinguished Catalan root
R_n is the image of z_h, which has the same period as y_0. The resulting
permutation F satisfies

    F(c_t)=c_(t+1) for 0<=t<2h.                           (5)

Thus it matches both short Snaperz root cones exactly. A power query
F^k(x) translates to one pi^k query by the two naming maps. Root membership
translates similarly, since y_0 and z_h lie on the same cycle.

The O(n) preliminary queries do not remove the exponential lower bound.
With K=2h+1 already exposed long-cycle labels, the coupling denominator
in (2) becomes N-K-2Q. The root-short probability is still included;
a duplicated sampled chain can simply be treated as a failed reduction
on that exceptional event. For large N, (2) still tends to zero at the
query scale under consideration.

This argument gives a lower bound even for algorithms promised the
specific short cone (3). It does not preserve the complete local gate
rule, all other Snaperz invariants, or any unproved constraint on p_n.

## 4. Catalan size makes the generic query bound exponential in n

Let C_n be the Catalan number, set

    d=3*floor(log2(C_n)/3),       N=2^d,

and use N of the Catalan names above. The unused Catalan states are fixed
points outside the root orbit. Whether a name is in this active subset
is known from beta inverse, so padding queries can be answered without
consulting pi. We have C_n/8<N<=C_n and

    d=2n-(3/2)log2(n)+O(1).

Substituting in (1) gives

    Omega(4^(n/3)/(sqrt(n)*sqrt(m)))                     (6)

up to absolute asymptotic constants. In particular this is exp(Omega(n))
for polynomial m, and still exponential when m=exp(o(n)). A computation
with exp(o(n)) total bit work cannot write exponents with more than
exp(o(n)) bits, so allowing very large binary exponents does not evade
this generic lower bound within the requested work budget.

The source distribution contains large prime root periods. These are
oracle permutations on Catalan states, **not constructed Snaperz cycles**.
Equation (6) proves no growth lower bound for the actual p_n and no
lower bound against algorithms that exploit its fixed local formula.

## 5. What supplies information beyond this interface

A first-hit flag is stronger than an ordinary power query. If a modified
process keeps a bit permanently zero after the first return, a binary
search over a known horizon finds that return with logarithmically many
flag queries. Evaluating the modified process's flag requires knowledge
of the intervening history; F^k(x) and M(x) do not supply it generically.
There is no contradiction with the earlier stopped-root-basin reduction.

A known, factorized multiple B of the period is another escape. Starting
with B, test F^(B/q)(r)=r for prime factors q, dividing B whenever the
test succeeds. At most log2(B) successful removals and one failed test
per supplied prime factor determine the order. Constructing B and its
factorization is part of that method's cost. A universal choice such as
C_n! has exponentially many bits and does not satisfy the target budget.

Finally, a readable membership formula may support direct set counting;
that is stronger than point-query access to the predicate. Countable
descriptions, exact aggregation identities, and
Snaperz-specific arithmetic can use information beyond black-box
membership. The theorem is a reason to require that additional mechanism,
not a reason to abandon those constructions or to declare the original
goal solved.

## 6. Finite verification

`oracle_counting.py` implements the cone-preserving relabelling, its power
and membership adapters, and the exact rational coupling bound. Its
finite audit cap is width 128; the mathematical reduction has no such cap.
The numerical scale routine deliberately reports an asymptotic scale,
not a concrete lower bound with an unspecified Omega constant removed.

Five tests check partial-bijection completion, the complete small Catalan
conjugacy and padding, the actual forward/backward cone, large-exponent
oracle translation, finite coupling calculations, and invalid promises.
These tests verify the reduction code; they do not replace the
distributional proof or prove anything about the actual large Snaperz
periods.

The audit exhausts all 6720 permutations on eight source labels whose
root lies in a five- or seven-cycle and whose remaining labels form one
other cycle. Their conjugates have Catalan width four and preserve its
five-state root cone. It checks every active label at four powers, plus
the cone and membership translations. The source cycles are explicitly
constructed controls, and their enumeration is charged.

Additional arithmetic-oracle controls run through Catalan width 128
without allocating the exponentially large source universe. Their source
period N-1 is supplied by definition, not discovered. The audit also
records exact rational coupling bounds at illustrative query budgets;
these numerical values do not replace the asymptotic lower-bound constant.

Reproduce from this directory:

```sh
python -m unittest test_oracle_counting
python oracle_counting_audit.py > results/powered-oracle-counting.json
```
