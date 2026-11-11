# Synchronized native blocks can create contact-lattice torsion

There are explicit native silent families, with every occupancy at most
six, whose contact lattices are not saturated. Their torsion groups are
cyclic of orders three, four and eight. Each constituent block has a
saturated rank-two contact lattice; the torsion is caused by the exact
temporal correlation between phase-shifted copies.

This is a new structural consequence of the existing silent buffers and
the twenty-cycle associated with the [six-cell invariant](six-cell-floor.md).
It does not refute the [integer contact conjecture](contact-lattice.md):
all the constructed products are nonerodible. Nor does it prove a
complexity lower bound or give a subexponential canonical counter.

## 1. The integer question

For an ordinary width-N cycle, its contact row at phase t is

    r_t[k] = [the length-k prefix is balanced],  1<=k<=N.

Let L be the integer row lattice in Z^N. It is saturated if every integer
vector in its rational span already belongs to L. Equivalently, Z^N/L
has no torsion. A vector v with dv in L but v not in L witnesses failure
of saturation. This is different from deficient rational rank: missing
contact columns cause rank deficiency but need not cause torsion.

The previous [product theorem](contact-product-lattices.md) gives the
exact synchronized row lattice and a saturation-preserving formula at
coprime component periods. The examples here show concretely that
saturation does not survive arbitrary synchronized products. They use
equal component periods, with carefully retained phase offsets.

## 2. A general cyclic-convolution construction

Suppose a native silent block U has even width w and primitive period
2q. Choose time zero in S_0. Suppose its only proper contact is possibly
cut one, so its row is

    e_w + [head=1] e_1.                                  (1)

Define h_s=[(A^(2s) U)_1=1], s modulo q. On odd phases the head is
positive even, so its contact indicator is zero. Form the product

    X = U || A^2 U || ... || A^(2(q-1)) U.                (2)

The blocks are balanced, and their terminal cells stay zero. Every
boundary gate is inactive, hence the blocks evolve independently. The
product is Catalan, is native, and has primitive period exactly 2q:
all blocks have the same sector phase, and each staggered-sector
boundary pair is (0,positive even), which is good. Its first block
alone requires the full period. It is nonerodible because
its first block is a permanent silent balanced prefix.

Let E mark all block endpoints and H_j mark the head of block j. At
odd times the contact row is exactly E. At time 2s it is

    E + sum_(j=0..q-1) h_(s+j) H_j.                     (3)

Put C[s,j]=h_(s+j). This is a cyclic-convolution matrix, with one spatial
column for each even phase shift. Subtracting the odd row E gives

    L(X) = Z E (+) {sum_j z_j H_j : z belongs to row_Z(C)}. (4)

The supports of E,H_0,...,H_(q-1) are disjoint, and each indicator has
entries one on its support. Their span is a primitive direct summand
of Z^(wq): choose one representative coordinate from each support and
use differences for its remaining coordinates. Thus

    Z^(wq)/L(X)
       ~= Z^(wq-q-1) (+) (Z^q / row_Z(C)).               (5)

No numerical rank estimate or discarded phase correlation enters this
identity. It connects physical Snaperz contacts to an integer
cyclic-convolution lattice.

Appending r additional copies of U at phase zero simply duplicates the
head column H_0 and the endpoint column. The indicator H_0 now also
marks those r new heads. Its support stays disjoint from the other
indicators and it remains primitive. Therefore (5) remains valid with
N=w(q+r) replacing wq. Rank and torsion stay unchanged.

## 3. Three explicit native families

The following component roots supply the hypothesis of (1). A zero
exponent is a number of trailing zero coordinates.

| Primitive period 2q | w | Root U | Even-time head-one indices s |
|---:|---:|---|---|
| 16 | 10 | (5,5,0^8) | 2,5,7 |
| 18 | 10 | (3,3,3,1,0^6) | 1,3,5,7 |
| 20 | 12 | (3,3,3,1,0,2,0^6) | 1,3,5,8 |

For each root, the finite certificate checks every scalar sweep, distinct
phases, the exact return, native-sector alternation, terminal zero and
the entire contact row. Every maximum occupancy is exactly six. Both
rows in (1) occur, so each component lattice is exactly

    Z e_1 (+) Z e_w,

which is saturated. The period-sixteen and period-eighteen buffers were
already used in the [core embedding](surplus-profiles.md); their cycles
are not claimed as new. The period-twenty component is from the latest
six-cell calculation.

Here are the three convolution lattices. Indices j start at zero.

| q | det C | Exact condition on z in row_Z(C) |
|---:|---:|---|
| 8 | 3 | sum_j z_j = 0 modulo 3 |
| 9 | 4 | sum_j z_j = 0 modulo 4 |
| 10 | -8 | 5 sum_(j even) z_j + sum_(j odd) z_j = 0 modulo 8 |

Each row satisfies its displayed congruence directly. Each congruence
map is onto its residue group because at least one coefficient is one.
Its kernel consequently has index 3,4,8 respectively. The independently
computed exact determinants give those same indices for row_Z(C), so
the inclusion is equality. This proves the entire quotient group,
without inferring it from rational rank or one modular check.

**Theorem.** For every r>=0 there are native silent Snaperz cycles with:

| Width N | Primitive period | Contact rank | Contact quotient Z^N/L |
|---|---:|---:|---|
| 80+10r | 16 | 9 | Z^(N-9) (+) Z/3Z |
| 90+10r | 18 | 10 | Z^(N-10) (+) Z/4Z |
| 120+12r | 20 | 11 | Z^(N-11) (+) Z/8Z |

Their states are (2) followed by r copies of U. In particular all three
families have torsion despite being products of saturated components.
The torsion order is fixed within each family; this theorem does not
establish unbounded torsion order.

There are explicit integer witnesses too. The certificate solves

    C^T lambda = d e_0

over the rationals and verifies that every coordinate of lambda is an
integer, where d is the indicated torsion order. The sum of lambda_s
times the physical row at time 2s, minus sum(lambda_s) times the row at
time one, is d H_0. The displayed congruence excludes a H_0 whenever
d does not divide a: its H_0 coefficient is one, one or five, each
coprime to the corresponding d. Hence H_0 has order exactly d in the
quotient, not merely order dividing d. With repeated blocks, H_0
includes their duplicated head coordinates as specified above.

Over a field of prime characteristic ell, contact rank drops by one
exactly when ell divides d. Thus these examples also distinguish
rational rank from rank in small characteristics. They do not change
the known full-rank statements on prime erodible or capped erodible
cycles.

## 4. Construction and independent verification

`construct` verifies the supplied fixed component in 16, 18 or 20 sweeps,
with an explicit cap. After that, arbitrary-time coordinates need one
phase reduction and one table lookup, independent of r. Explicit state
output costs O(N) coordinates and has a separate materialization cap.
The input r can be written in binary; a symbolic large width never
forces the code to expand the state. These are easy noncanonical
families whose short periods are proved, not a general period oracle.

Three new tests and fourteen with the two lattice suites pass. They
check full physical products, independent integer-lattice membership
on every binary reduced vector, negative and larger coefficients,
all three exact determinants, primitive periods, duplicate columns,
huge symbolic widths and honest construction/output caps.

The audit records:

* the three complete component cycles and all three integer matrices;
* determinants and witness coefficients from independent rational
  elimination, plus independent Euclidean integer bases;
* ranks modulo 2,3,5,7, agreeing with the quotient theorem;
* complete scalar product cycles for r=0,1,8,64, including the full
  ambient torsion-witness identity at every tested width;
* 36 independent coordinate queries with r=10^100 and large times.

Across its eighteen constructor calls, component construction uses
324 sweeps and 3,156 gates. Independent scalar checks use 54 component
sweeps / 526 gates and 216 product sweeps / 63,324 gates. Contact scans,
rational and modular elimination, output coordinates and integer-witness
checks have separate selected-work ledgers. Nine source hashes are
recorded. There is no state-space census or enlarged orbit search in
this verification.

## 5. What remains open

The erodible integer contact conjecture is still unresolved. The new
families have zero contact columns inside their silent blocks, so their
failure of saturation is outside its hypothesis. They do show that a
general proof cannot obtain saturation merely by decomposing a cycle
into saturated independent components; the temporal correlations must
be controlled. The existing coprime-period theorem remains valid.

The later [wave-marginal theorem](wave-contact-marginals.md) identifies
a positive noncoprime class: complete phase groups of the explicit
cap-four waves. Their head words obey a three-time identity that makes
the contact differences equivalent to compatible signed CRT marginals.
Those products are saturated. The specific identity is absent from the
three native component words used here, so both conclusions coexist.

The later [odd-cycle wave construction](odd-cycle-wave-contacts.md) gives
unbounded torsion rank and order: selected cap-four wave phases realize
(Z/2)^k for arbitrary k. These selections use graph parity and retain
only part of each phase group; their components are still saturated.
They have no native-sector promise, and their torsion exponent remains
two. This is separate from the fixed native Z/3, Z/4 and Z/8 families here.

The original counting objective remains open too. These families are
explicit, noncanonical, short-period systems. Their integer structure
is a mathematical detour and a precise warning about synchronized
decompositions, not evidence of a subexponential canonical recurrence.

Implementation: [phase_contact_torsion.py](phase_contact_torsion.py).
Audit: [phase_contact_torsion_audit.py](phase_contact_torsion_audit.py).
Certificate: [results/phase-contact-torsion.json](results/phase-contact-torsion.json).

```sh
python -m unittest test_phase_contact_torsion test_contact_product_lattice test_contact_lattice
python phase_contact_torsion_audit.py
```
