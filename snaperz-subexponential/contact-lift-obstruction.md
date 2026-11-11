# Periodic mass projections can hide a silent core inside erodible snapshots

The contact-lattice detour has found a precise obstruction to extending
the conjecture by the existing full/stopped-sweep projection. There is a
five-step controlled loop on six cells such that:

* every snapshot is an ordinary erodible state;
* every prefix has a contact somewhere in the loop;
* every transition is exactly A or P;
* its integer contact lattice has rank five, with quotient Z.

Nevertheless **no ordinary erodible orbit at any larger width can have
this repeated mass-projected history**. A sixteen-vertex one-particle
compatibility graph proves the exclusion. The loop does have ordinary
nonerodible realizations: a silent eight-cell cycle realizes it, and any
Catalan suffix can be appended independently. This gives an all-width
family of misleading projected histories, rather than an unrealizable
binary contact table.

The [period-21 follow-up](period21-erodible-family.md) now refutes the
integer contact conjecture for actual ordinary erodible cycles. The
controlled obstruction here remains valid. No subexponential counter or counting lower
bound follows. The useful new ingredient is a finite, exact compatibility
test for a **supplied periodic projected word**, and the reason the simple
controlled induction fails even with an erodible-state promise.

Implementation: [contact_lift_obstruction.py](contact_lift_obstruction.py).
Verification: [tests](test_contact_lift_obstruction.py),
[audit](contact_lift_audit.py), [results](results/contact-lift-obstruction.json).

## 1. The controlled loop and its exact lattice

Let A be the ordinary sweep and P stop strictly before the source's last
occupied coordinate. The following table is a direct gate calculation.
The six contact columns are numbered from one; column six is constant.

| t | State s_t | Next control | Contact row |
| ---: | --- | :---: | --- |
| 0 | (1,1,2,0,2,0) | A | (1,1,0,1,0,1) |
| 1 | (2,0,1,3,0,0) | P | (0,1,1,0,0,1) |
| 2 | (1,2,0,3,0,0) | A | (1,0,1,0,0,1) |
| 3 | (3,0,0,2,1,0) | A | (0,0,1,0,0,1) |
| 4 | (2,1,0,1,1,1) | A | (0,0,1,1,1,1) |

The last transition returns to s_0. These are five distinct Catalan
states. Every contact column is nonempty. Each row satisfies

    c_3 + c_4 - c_5 - c_6 = 0.                          (1)

The determinant of the five rows restricted to columns 1,...,5 is +1.
Consequently their row lattice is exactly

    L = {v in Z^6 : v_3+v_4-v_5-v_6=0},
    Z^6/L ~= Z.                                        (2)

To see that there is no hidden finite index, projection onto the first
five coordinates is a bijection from the kernel in (2) to Z^5: the last
coordinate is forced to be v_3+v_4-v_5. The unit minor generates all five
projected coordinates. This is a saturated rank-five lattice.

### These are genuinely erodible snapshots

The ordinary A-cycle through s_0 has primitive period sixteen. The five
displayed states occur at its phases 0,1,13,14,15. Its erasure deletion
times from s_0 are

    3, 12, 13, 16, 18, 19.

Thus s_0 erases completely; ordinary erasure-core invariance proves the
same for every displayed state. The audit also erases all five states
independently. There is no appeal to projected contact coverage to label
these states erodible.

At s_1 the single P step has the same endpoint as twelve ordinary sweeps.
Thus the controlled loop suppresses eleven intervening ordinary phases.
One omitted state, ordinary phase four,

    (2,1,0,2,0,1),  with contact row (0,0,1,0,1,1),

has value -1 under (1). Adding its row to the five displayed rows gives
a six-by-six determinant +1. The actual ordinary sixteen-cycle therefore
has the full integer lattice, as already covered by the known cap-four
case. The five-step loop is not an ordinary counterexample and its five
steps cannot be reported as the physical period.

## 2. A general one-particle compatibility graph

Let s_0,...,s_(p-1) be any supplied cyclic word of width-m Catalan states,
with every edge in {A,P}. It need not have primitive word period p.
Let pi_m retain the first m units of mass and m coordinates, as in the
[mass-prefix theorem](mass-prefix-obstruction.md).

Every one-particle lift of s_t has the form lambda(s_t,r), with

    0 <= r <= h_t,  h_t = m-lastpos(s_t),

using zero-based occupied positions. It adds a unit at position m-r and
appends a coordinate. Fibre r=0 is exactly a terminal-one lift.

The [controlled peak theorem](controlled-peak-recursion.md) gives:

    projected next base = P(s_t) if r=h_t, else A(s_t),  (3)

independently of whether the upper sweep is A or P. Its explicit integer
fibre table then determines r' from h_t, r, h(A s_t)-h_t and the upper
control.

Construct a directed graph with vertices (t,r), t modulo p. Include an
edge labelled U in {A,P} precisely when U applied to lambda(s_t,r) is
lambda(s_(t+1),r'). Formula (3) and the fibre table construct every edge.
There are at most p(m+1) vertices and two outgoing labelled edges per
vertex. Precompute A(s_t), P(s_t), heights and the two allowed-base tests
once per phase, then use constant many arithmetic operations per fibre.

The compiler uses O(pm) selected arithmetic/coordinate work and O(pm)
stored entries, given the explicit word. Integer sizes and indexing add
bit costs. It performs 2p base sweeps, with O(pm) gates; it does not sweep
every lifted state or construct any larger ordinary orbit. Word discovery
is outside this supplied-input bound.

Find strongly connected components. A vertex is **cyclic** if it belongs
to a component of size greater than one or has a self-loop. This includes
lifts whose periods are multiples of p. Testing only returns after one
supplied lap would be wrong: the fixed width-one word (1) has an ordinary
width-two lift of period two.

### Uniform exclusion theorem

**If no cyclic vertex has r=0, no ordinary erodible orbit at any width
N>m has this periodic pi_m history.** If the graph has no cyclic vertices
at all, it excludes every ordinary realization at every width N>m.

Proof: suppose x_t is such an ordinary periodic realization. Its first
m+1 particles form z_t=pi_(m+1)(x_t). For N=m+1 this follows A; for larger
N its steps belong to {A,P}. Its base is s_(t mod p), so the fibre states
(t mod p,r_t) follow graph edges. Ordinary periodicity and the phase
coordinate give a closed graph walk, even if the ordinary period is a
multiple of the projected one. Every visited vertex is cyclic.

For any N>m, prefix contact at cut m is equivalent to the (m+1)-st
particle being at position m, hence to r_t=0. Indeed Catalan validity
puts that particle at or left of m; being at m means exactly m earlier
particles lie in the first m cells. If cyclic vertices never have r=0,
the actual cut m never contacts zero. The
[prefix-contact theorem](periodic-contact-transfer.md) therefore makes
the ordinary orbit nonerodible. This proves the claim.

A terminal cyclic vertex is a certificate of a periodic **controlled**
one-particle lift. It is only a necessary condition for an ordinary
erodible realization at a still larger width. The compiler does not
interpret that positive outcome as an ordinary realization or membership
certificate. A construction cap gives no verdict at all.

Allowing only upper A edges gives the exact ordinary one-particle lift
graph. A cycle then supplies an ordinary realization at width m+1; its
absence excludes that width. Restricting upper controls this way is not
sound for excluding arbitrary larger widths.

## 3. The complete sixteen-vertex certificate

For the six-cell loop, the base heights are (2,3,3,2,1). The entire graph
is below. Each entry gives the next fibre at phase t+1 modulo five;
"both" means the upper A and P controls give that same edge.

| t | r | Successors |
| ---: | ---: | --- |
| 0 | 0 | 0, both |
| 0 | 1 | 1, both |
| 0 | 2 | 3, both |
| 1 | 0,1,2 | none |
| 1 | 3 | 2 under A; 3 under P |
| 2 | 0 | 0, both |
| 2 | 1 | 2, both |
| 2 | 2 | 1 under A; 2 under P |
| 2 | 3 | none |
| 3 | 0 | 1, both |
| 3 | 1 | 0 under A; 1 under P |
| 3 | 2 | none |
| 4 | 0 | 0, both |
| 4 | 1 | 2, both |

There are sixteen vertices and twenty-two labelled edges. The only cyclic
vertices, in cyclic order, are

    (0,2), (1,3), (2,2), (3,1), (4,1).                  (4)

Their upper controls have the pattern (*,A,A,P,*), where either control
works at *. In particular no cyclic fibre is zero. Therefore:

* every periodic ordinary realization at N>6 is nonerodible;
* none exists at N=7, since the only cyclic component requires an upper P;
* no realization at N=6 exists, because the displayed P edge differs
  from the ordinary A edge.

The graph construction costs 456 selected operations and 44 base gates
in the saved ledger. These counts construct the certificate from the
five supplied states; they do not discover those states or their word.

## 4. Physical realizations at every width from eight onward

Let

    U = (1,1,2,0,3,0,1,0).

Its five ordinary phases are

    (1,1,2,0,3,0,1,0)
    (2,0,1,4,0,0,1,0)
    (1,2,0,3,1,0,1,0)
    (3,0,0,2,1,2,0,0)
    (2,1,0,1,1,2,1,0).

One more ordinary sweep returns to U. The phases are distinct, every
terminal coordinate is zero, and their first-six-mass projections are
exactly s_0,...,s_4. This is a silent ordinary five-cycle of width eight,
so width eight is the minimum ordinary realization width. Its use here
is a realization of the projection obstruction; the existence of this
small bounded-occupancy cycle is not claimed as a new classification.

For any Catalan word y, the full state U||y evolves independently in its
two factors: the gate across their boundary always has zero left input.
Consequently

    pi_6(A^t(U||y)) = s_(t mod 5)                       (5)

for all integer t. Its ordinary period is lcm(5,period(y)), with the
empty suffix assigned period one. Every such state is nonerodible because
U is a permanent silent balanced prefix.

At width N>=8 this gives C_(N-8) distinct sources at the displayed phase,
all with the same entire projected history and all passing the snapshot
erodibility and projected-contact-coverage promises. There is even an
exponential subfamily with **exactly the same erasure core eight**. For
N>=9, put k=N-8 and let y run through concatenations

    R_(b_1) || ... || R_(b_j),  b_1+...+b_j=k, b_i>=1.

The proved [root-append identity](erodible-power-rank.md) makes every such
y erodible. Prime-factor boundaries recover its composition uniquely,
so there are 2^(k-1)=2^(N-9) distinct tails. The independent shield/core
decomposition then gives c(U||y)=8. This is an exponential family of
false positives for the stated projected promise, not a lower bound on
all algorithms or on growing-width observations.

## 5. A second attempted shortcut also has a physical counterexample

One possible integer elimination rule is to certify e_j whenever a raw
contact row, or a difference of two raw contact rows, has only coordinate
j left after removing already certified coordinate directions. Repeat
to closure. This is sound but incomplete even on ordinary erodible cycles.

On the period-fourteen cycle through

    (1,1,1,1,1,3,0,0,1,2,1,0),

the complete closure removes columns 7, then 10, then 5, and stops with
nine unresolved columns. The saved projected rows, including zero for
single-row tests, have no pair at Hamming distance one. Eligibility is
monotone under removing more certified coordinates, so taking every
available direction at each stage computes the maximal closure; a
different removal order cannot repair the failure. The full integer
lattice is nevertheless Z^12 by the already established cap-four theorem.

This excludes only that elementary row/pair elimination strategy.
General integer combinations remain available. The example is retained
to avoid reviving the same proposed induction from a larger finite sample.

## 6. Audit and next question

All 26 tests in the new suite and the three related suites pass. Tests
compare graph edges with independent lifted sweeps, cyclic vertices with
direct reachability, larger-period lifts, caps, the exact integer minors,
and actual ordinary projections.

The fresh audit checks all 23,712 states at widths two through ten, in
825 ordinary cycles. Their 6,873 projected cyclic words include 901 from
erodible parent cycles; none is falsely excluded. In 1,787 cases the
projected primitive period is smaller than the parent's period. The
compiler handles that multiplicity correctly. These graph constructions
use 602,896 vertices in total and 15,302,484 selected operations, including
321,048 full/stopped base sweeps and 1,130,964 base gates.

The product controls check all 2,056 Catalan suffixes through width eight
for ten ordinary sweeps, and all 256 root-composition tails through that
width have their exact core eight checked independently. Separate scalar
references use 64,867 ordinary sweeps / 637,585 gates and 29,472 erasure
sweeps / 228,797 gates. Projection scans, arithmetic, and word-period
comparisons have their own ledgers.

All nineteen current source hashes and two fixture hashes match. Historical
implementation hashes match too. One old documentation hash, for
controlled-peak-recursion.md, differs because that note has acquired
follow-up material; both hashes are explicitly recorded. No historical
numerical result is reused in place of the fresh checks above.

This detour does not prove the ordinary erodible lattice conjecture.
It shows exactly why unrestricted A/P induction is too weak, and gives
a physical mechanism that rejects this rank-deficient example:
the next-particle feedback forces a permanently missing contact. A
subsequent [period-21 family](period21-erodible-family.md) shows that lattice
annihilators do not generally force such an obstruction under the ordinary
boundary rule. Its repeated particle boundary instead gives a constructive
erasure transformation. The original counting objective remains open.
