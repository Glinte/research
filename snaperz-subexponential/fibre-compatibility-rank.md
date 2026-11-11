# Exponential rank of an exact fibre/history boundary

**Result:** an exact uniform compatibility interface between a deleted
ECO fibre and a proposed retained history has separated rank at least
2^min(k,m-2), at retained/deleted widths m,k. This holds over every field,
with arbitrary basis functions and signed cancellation. Boolean and
nonnegative factorizations have the same lower bound. A balanced split
therefore cannot use a subexponential-dimensional linear boundary vector.

This is stronger than counting explicit profiles: packing their values
into a few unrestricted scalars does not defeat the linear rank bound.
It is also different from the [temporal transfer bound](temporal-transfer-obstruction.md),
which depends on the canonical period. The present exponential bound is
unconditional but applies to a **uniform fibre/history compatibility
interface**, not to the single canonical pulse-count query.

The subsequent [correlated-counting reduction](correlated-fibre-counting.md)
addresses summation of compact products: arbitrary pairwise exclusions on
the same physical control bits already encode independent-set counting.
Its general computational barrier is conditional on #ETH, while the rank
bound here is unconditional. Neither transfers to the canonical count
without an additional reduction.

The same compatibility function has a product formula with only r factors.
Consequently this theorem is not a lower bound for general implicit
algorithms or general tensor-network contraction. It identifies a specific
operation that loses the available compression: replacing all multiplicative
constraints across the indicated boundary by one short linear message.

## 1. A physical identity minor

Use the fixed Catalan completions X_B from the
[fibre-readout theorem](fibre-readout-obstruction.md), with

    N=m+k,  r=min(k,m-2),  B in {0,1}^r.

Every completion starts with the same projected state (m-1,1,0,...,0)
and physical head m-1. Its actual projected choices during the next r
sweeps are precisely B, where 0 denotes P_m and 1 denotes A_m. The
alternatives differ at each of those steps, so their labels are unique.

For a candidate word C in {0,1}^r, let K(B,C) be one if that word is the
actual projected history of X_B, and zero otherwise. Then

    K(B,C) = 1 exactly when B=C.

The resulting 2^r by 2^r submatrix is the identity. In particular its
determinant is one and its rank is 2^r over **every** field, including
characteristic two. Any larger exact compatibility kernel containing
these initial completions and candidate histories has at least this rank.
Each row comes from one fixed physical trajectory; no step changes the
hidden completion. No canonical period or orbit enumeration is used.

## 2. What a separated linear boundary would require

Suppose the interface has the form

    K(B,C) = sum_(j=1)^d f_j(B) g_j(C).                            (1)

The functions f_j and g_j may be arbitrary, nonlinear, and computed at
no charge. Their values may have unlimited precision. The interface may
include an arbitrary fixed bilinear form instead of the displayed dot
product; absorb that form into either side. Factoring the identity minor
as an M by d matrix times a d by M matrix, M=2^r, gives

    d >= 2^r.                                                     (2)

Thus switching from literal fibre labels to arbitrary learned, arithmetic,
or symbolic basis functions cannot produce a small **linear** compatibility
space. Signed coefficients and exact cancellation do not help. For a
balanced split, explicit storage or contraction of such a boundary vector
requires exp(Omega(N)) entries, even with free construction of its features.

For Boolean existential compatibility, a sum of products means an OR of
rectangles. A rectangle containing two diagonal ones also contains an
off-diagonal zero and is invalid. Every rectangle covers at most one
diagonal entry, so at least 2^r rectangles are needed. For a nonnegative
factorization the support argument is identical; the field-rank argument
already includes real nonnegative factorizations.

More generally, a tensor-network cut that places all completion data on
one side and all candidate-history data on the other satisfies

    product_(edges e crossing the cut) D_e >= 2^r,
    sum_e log2(D_e) >= r.                                        (3)

Expanding the crossing indices produces (1). Equation (3) concerns this
particular separated cut. It does not prove a large bond on every layout,
large treewidth, or exponential total contraction cost: a factored network
can interleave the two inputs bit by bit, as the next section demonstrates.
An implicit vector with exponentially many coordinates is also not charged
as an explicit vector unless the algorithm materializes or visits them.

## 3. A bounded-degree nonlinear extension

Allow d arbitrary completion features z_1(B),...,z_d(B), but require that
every candidate-history query be a polynomial in those features of total
degree at most D. The polynomial and all its coefficients may depend
arbitrarily on C. There are at most binomial(d+D,D) monomials, so expansion
again gives a separated factorization. Necessarily,

    binomial(d+D,D) >= 2^r.                                      (4)

Some consequences:

* One scalar feature requires D>=2^r-1.
* An affine decoder requires d+1>=2^r; the constant term is one feature.
* Fixed D requires exponentially many features as r grows.
* With polynomially many features in N, a balanced split requires
  D=Omega(N/log N). To see this, D=o(N/log N) would give
  log2 binomial(d+D,D)<=D log2(d+D)=o(N), contradicting (4).

These are necessary capacity bounds, not constructions at those bounds.
They do not bound arithmetic-circuit size: repeated squaring produces
exponential degree using only linearly many multiplications. In a supplied
field of 2^r elements, encoding B as the element z_B even gives the exact
one-feature formula 1-(z_B-z_C)^(2^r-1). It has the required exponential
degree but can be evaluated with O(r) field multiplications. This example
assumes a field representation is supplied; no field construction is being
used as a counting algorithm.

## 4. A compact exact product and aggregate count

For bit values, define e(b,c)=1-b-c+2bc. It is one when b=c and zero
otherwise, over any field. Therefore

    K(B,C) = product_(i=0)^(r-1) (1-B_i-C_i+2 B_i C_i).           (5)

This formula uses r factors and O(r) scalar arithmetic operations on
supplied bits. Its degree in the completion bits is r. Expanding it into
separated linear features requires the full exponential rank; leaving the
product intact avoids that expansion. The implementation accounts for
packed integers as r-bit data, not constant-bit registers. Bit extraction
and input/output handling have polynomial bit cost.

There is also an exact aggregate count on the witness family. If a set of
q distinct indexed control bits is prescribed consistently, exactly
2^(r-q) fixed physical completions satisfy it. Contradictory prescriptions
give zero. The query can be processed with a dictionary or a bit mask,
without building any compatibility matrix. This remains true for queries
in any order, not just successive history prefixes.

Thus exponential separated rank does not imply that every aggregate query
is hard. Equations (5) and the partial-query count are working compact
interfaces for the readout window. Their existence also prevents using
this theorem as a blanket rejection of nonlinear symbolic constraints.

## 5. Consequence for the counting search

The constructive continuation was checked at the first head reset. For
a full state starting (1,b,z), the next sweep is exactly

    A(1,b,z) = (b+1,0,A(z)).

Together with the positive-head injection formula, this reduces to the
already studied one-zero weighted section. Re-encoding the positive
composition does not yet supply a new closed long-time map. The obstacle
is composition through repeated resets, not storage of this finite input.

Stop attempts to enforce deleted-fibre compatibility by a small separated
linear feature vector, even if it permits arbitrary basis functions or
signed weights. A viable successor can retain products or other nonlinear
constraints, interleave access to the two descriptions, or restrict the
domain using a separately proved canonical invariant. It must still
construct and compose long-time constraints at subexponential cost.

The canonical restriction is essential: among these witnesses, only the
all-one word is proved to occur at the specified canonical checkpoint.
Restricting to that single row destroys the rank lower bound. Nor is
K(B,C) the original pulse count. No exponential canonical period bound,
subexponential canonical counter, or general counting impossibility has
been proved here.

## 6. Reproduction

[The implementation](fibre_compatibility.py) obtains controls from literal
physical sweeps and certifies the identity minor by their distinctness.
It also implements the factored decoder, partial-query counts, and exact
integer degree-capacity bounds. Seven tests compare every matrix entry
through r=7, exhaustive partial queries, unbalanced splits, and arithmetic
in small characteristics. Large packed examples never enumerate a matrix.

The [audit](fibre_compatibility_audit.py) checks identity minors through
r=9 and unbalanced splits, then verifies compact queries on literal
physical readouts through r=1,022. It records exact polynomial-capacity
bounds, including minimum degree 303 with 1,022 arbitrary features and
degree 67 with 1,044,484 features. These remain necessary bounds, not
constructed decoders. Small verified prime fields independently check
the high-degree, one-feature escape on every input pair.

The [raw results](results/fibre-compatibility-rank.json) charge 10,010
physical sweeps, 2,789,806 physical gate evaluations, and the additional
projected gate checks. No complete physical lap or large compatibility
matrix is materialized.

```sh
python3 -m unittest -v test_fibre_compatibility.py
python3 fibre_compatibility_audit.py > results/fibre-compatibility-rank.json
```
