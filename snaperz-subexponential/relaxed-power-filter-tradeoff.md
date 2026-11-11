# False positives trade representation size for survivor work

Allowing false positives does evade the preceding exact-rank statement
by itself. It does not make both the representation and a universal
enumerate-and-verify fallback small.

**Theorem.** Use the [combined-filter power witnesses](filtered-power-rank.md):
r>=1, 5r+917<=k<=8r+936, n>=4r+468+k, and N=2^r. Consider any sound
Boolean outer approximation to the relation z=A_n^k(x), on inputs and
outputs satisfying erodibility, both root colors, and all the known
return-section filters. Suppose its predicate has an exact separated
linear representation of dimension D at the aligned binary cut after
8r+936 positions.

Let B be the average number of accepted witness outputs per witness
input, including the one correct output. Over the reals or rationals,

    D B >= N.                                             (1)

Over every field,

    D (2B-1) >= N.                                        (2)

If at most B_max witness outputs are accepted in every row, the stronger
bound D B_max>=N holds over every field. These bounds permit arbitrary
sound nonlinear filters internally; the requirement is on the separated
linear representation of their final Boolean acceptance predicate.

Thus a subexponential interface leaves exponentially many candidates
for some promised input. An algorithm that materializes that interface
and then enumerates all surviving endpoints has exponential worst-case
work. The trade-off also holds in expectation for randomized filters.
There is no assumption that the canonical period grows exponentially.

This is a limitation of a universal endpoint-filtering method, not a
lower bound for scalar counting or canonical membership. These linear
powers themselves can be evaluated in polynomial time by direct sweeps.
Implicit or nonlinear representations, query-specific constructions,
other cuts/encodings, and symbolic correction of many false positives
remain outside the theorem.

## 1. The physical witnesses supply a sound diagonal

The preceding construction gives distinct x_1,...,x_N and distinct
z_i=A^k(x_i). Their encoded inputs have a common suffix, and their
encoded outputs have a common prefix. Consequently the spatially
separated representation induces a matrix

    M_ij = filter(x_i,z_j),       rank(M)<=D.

Every cross pair meets the combined promise. Soundness gives M_ii=1.
Every off-diagonal one is a genuine false positive, since A^k is
injective. Write

    S=sum_ij M_ij=N B,       F=S-N.

These count only the selected witness outputs; accepting other physical
outputs can only increase a candidate-enumeration cost.

## 2. Real rank controls the total number of survivors

For any real square matrix M of rank d, the singular-value inequality
gives

    |trace(M)| <= sqrt(d) ||M||_F.

For the Boolean matrix above, trace(M)=N and ||M||_F^2=S. Therefore
N^2<=d S<=D S, proving (1). Equivalently,

    F >= N^2/D-N.                                         (3)

The same proof works for real-valued acceptance probabilities in [0,1]
with diagonal one, since sum M_ij^2<=sum M_ij. In that case B is an
expected acceptance mass rather than the size of a Boolean support.
It does not identify the support size of an arbitrary signed or
unbounded weighted kernel with its numerical sum.

More generally, if diagonal acceptance probabilities are at least
1-eta, the right side of (1) becomes (1-eta)^2 N. A small two-sided
error therefore does not remove this particular size-versus-mass trade-off.

## 3. Boolean predicates over finite fields

The Frobenius argument does not apply to finite-field rank. There are
two direct combinatorial substitutes.

First choose d independent rows spanning the row space. Every column
is nonzero, because of its diagonal one. Hence the supports of those d
rows cover all N columns. If every row has at most B_max ones,

    N <= d B_max <= D B_max.

For an average bound, make an undirected graph on the N indices, with
edge {i,j} whenever M_ij=1 or M_ji=1, for i!=j. It has at most S-N
edges. A random vertex ordering selects an independent set by retaining
each vertex that precedes all its neighbors. Its expected size is

    sum_i 1/(degree(i)+1) >= N^2/(2(S-N)+N).

Some independent set has at least that size. The corresponding
principal submatrix of M is the identity, over any field. Thus

    D >= rank(M) >= N^2/(2S-N),

which proves (2). No probabilistic assertion about the dynamics is used;
the random ordering is only an averaging proof of an independent set.

## 4. Randomization and chains

For each random seed omega, let M_omega be a sound Boolean predicate
with a represented dimension D_omega>=1. Put B_omega=S_omega/N. From
(1), and convexity of the reciprocal,

    E B_omega >= N E(1/D_omega) >= N/(E D_omega).           (4)

Thus `(E D)(E B)>=N`. If each supplied input has at most b expected
accepted witness outputs, E B<=b and `(E D)b>=N`. Over an arbitrary
field the same argument using (2) gives `(E D)(2b-1)>=N`.

In particular, if materializing the final representation costs at
least D and a fallback enumerates every surviving endpoint, its expected
work on some witness query is at least

    E D + max_i E(number of survivors for input i)
       >= 2 sqrt(N)                       over the reals,
       >= sqrt(2N)+1/2                    over any field. (5)

The compiler and its random distribution are shared by all input
queries at that width. Query-dependent compilation is not covered.
With r=floor((n-1385)/9), these are exp(Omega(n)) worst-case bounds
for this interface at every sufficiently large width. Reusing a table
can amortize its construction but does not change the size-survivor
trade-off itself. A sequential verifier that stops on the first correct
candidate is not charged for unexamined candidates by this theorem.

A cascade need not use independent filters. If its final intersection
has dimension D, that D obeys the theorem. For individual Boolean
filters with dimensions D_1,...,D_l, the usual tensor product gives an
intersection representation of dimension at most product D_i, hence

    (product D_i) B >= N

over the reals. This is a necessary condition, not a claim that the
product construction is optimal or that evaluating separate tests
requires explicitly constructing their full product.

If every wrong witness pair has survival probability at most rho, then
E B<=1+(N-1)rho. Consequently

    (E D)[1+(N-1)rho] >= N.                               (6)

Constant rho permits constant D. Making the expected candidate count
subexponential forces exponential expected D in this representation.
This uses a pointwise survival guarantee; an average training error
cannot be substituted for it.

## 5. Balanced hashes attain the real trade-off

The dependence in (1) is sharp. Label the N witnesses by r-bit strings.
For a rank-t binary matrix H, accept (u,v) exactly when H u=H v.
There are q=2^t equal buckets, each with N/q labels. Its acceptance
matrix is a disjoint union of q all-one blocks, so

    D=q,       B=N/q,       D B=N.                        (7)

A separated representation uses the one-hot bucket vectors. This is
only a control on the supplied witness labels; it is not a constructor
for the whole physical relation or canonical membership.

Stacking hash rows intersects the filters. Only the rank of the stacked
rows matters: a repeated or dependent row does not reduce B. For a
uniform full-rank t-by-r matrix and any fixed nonzero difference, the
exact collision probability is

    (2^(r-t)-1)/(2^r-1).

Indeed uniform full-rank maps have the same collision probability for
every nonzero vector, by invertible changes of coordinates. Each kernel
contains exactly 2^(r-t)-1 nonzero vectors. Averaging over those vectors
gives the formula. No independence of the individual row tests is assumed.

These examples demonstrate why false positives cannot simply be ignored
in applying the exact-rank theorem: a very small sound filter exists on
this matrix, but its accepted lists are correspondingly large.

## Verification and next target

[relaxed_power_filters.py](relaxed_power_filters.py) checks exact ranks
over the rationals and characteristics 2, 3, and 5. The
[saved audit](results/relaxed-power-filter-tradeoff.json) covers every
sound Boolean matrix of sizes one through four (4165 matrices), another
54 nonsymmetric matrices, and 20 balanced-hash equality cases. It makes
16972 exact rank calculations, loading 314508 matrix entries and
performing 190583 elimination entry updates. These are audit work
counters, not claimed bit-operation bounds.

Exact hash collision checks enumerate 70510 row matrices at widths at
most four, including 23132 full-rank maps and 345122 nonzero-difference
checks. Symbolic controls at label widths 128 and 1024 enumerate no
labels. In particular, repeating eight independent tests 128 times
leaves dimension 256 and 2^120 candidates among 2^128 labels; using 64
independent tests gives dimension and candidate count both 2^64.

The physical control reconstructs four combined-promise witnesses at
width 1403 and power 927, verifies their section ancestry and full
powered outputs, and checks all sixteen cross-pairs. The ledger records
455292 constructor inverse gates, 482916 prefix-erasure gates, and
5198616 physical power gates. The hashes act on these supplied labels,
not on arbitrary physical inputs. Tests additionally check field-dependent
rank, uneven row budgets, dependent chains, and randomized mixtures with
nonconstant dimensions.

```sh
python relaxed_power_filters.py results/relaxed-power-filter-tradeoff.json
python -m unittest test_relaxed_power_filters test_filtered_power_rank
```

The remaining productive filter target is an efficiently countable
canonical set, or a symbolic method that handles many surviving endpoints
without forming these linear interfaces or listing the endpoints.
The theorem does not show that a large relaxed set is expensive to count:
the correct power relation itself has exactly one output per input even
though its spatial rank is large.
