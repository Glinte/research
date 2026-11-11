# Seventeen cells recognize the sixteen-zero suspension and its clock

**Theorem.** On Catalan states of width n>=17, membership in the known
invariant suspension I_16, and the distance to its next section visit,
are determined by the first seventeen occupancies. A fixed finite table
and integer comparisons evaluate both without any physical sweep. The
table is obtained from the existing finite universal prefix certificate,
not from a canonical orbit at the queried width.

This gives a faster exact test for a known invariant, not a new canonical
membership criterion. I_16 contains other cycles. Its next-section clock
is bounded by n+449; this result does not evaluate the long canonical
period or its induced return orbit.

## 1. A disjoint prefix description

Let U=(1,...,1) have sixteen cells, and let S be the section of states
starting with (H,0^16), H>=17. The suspension I_16 consists of all cycles
meeting S. Write

    P_t=A_16^t U,                       0<=t<=435.

These 436 distinct prefixes are balanced. Every positive-time P_t ends
in zero. The next isolated sweep ends in one and activates the boundary
against the first tail occupancy c>=1. Define F_j(c), 0<=j<=30, to be the
affine sixteen-cell response prefixes stored by
[certify_prefix_identity](sixteen_section.py), after 436+j full sweeps
from U followed by a nonempty Catalan tail. Throughout this response,
the first tail coordinate is zero. Every F_j has mass 16+c, with

    F_15(c)=(c+16,0^15),
    F_30(c)=(c+1,1^15).

The certificate proves these statements for every integer c>=1 and every
admissible tail. It also verifies all gate branches and the boundary
behavior, rather than extrapolating a finite set of c values.

For a Catalan x of width at least seventeen, exactly the following three
disjoint cases describe I_16:

| Case | First sixteen occupancies | Seventeenth occupancy |
| --- | --- | --- |
| Autonomous | P_t, 0<=t<=435 | unrestricted |
| Response | F_j(c), 0<=j<30, c>=1 | zero |
| Drain | (a,1^15), a>=2 | unrestricted |

In a response match, c is recovered as sum(x[:16])-16. The thirty affine
patterns are distinct for every positive c. They have positive surplus,
so cannot coincide with an autonomous prefix. None has drain shape.
F_30 belongs to the drain case and is intentionally omitted from the
response table.

## 2. Why the prefix criterion is exact

First, cycles meeting U followed by a Catalan tail are exactly I_16.
The universal response reaches S at time 451, because F_15(c) has the
required first sixteen entries and the next entry is zero. Conversely,
starting in S with head H, the first sixteen entries become U after
H-1 sweeps. During this initial expansion the head decreases by one per
sweep and the trailing ones transmit the outgoing unit. No information
from the remote tail changes those sixteen entries.

Every orbit segment between successive U-prefix visits has exactly the
three forms above: 436 autonomous states, thirty response states, and
c drain states with heads c+1,c,...,2. The established first-return
duration is 466+c. This proves that every I_16 state passes the test.

For the converse, each admitted prefix works with every Catalan
completion satisfying the stated seventeenth-coordinate condition.
For P_t||z, the tail z is Catalan and

    P_t||z = A^t(U||A_tail^(-t) z),

since the boundary stays inactive during the first t sweeps. Thus this
state lies on an orbit meeting the U-prefix section. For F_j(c)||0||z,
the remaining affine response is valid independently of z and reaches
(c+1,1^15)||0||z' after 30-j sweeps. Finally any drain prefix (a,1^15)
becomes U after a-1 sweeps, injecting one unit into the tail each time.
The resulting tail is Catalan because the full state is Catalan and its
prefix is balanced. All three admitted cases therefore belong to I_16.

This proof requires that the input is Catalan. Reading and validating a
complete input is a separate linear-time operation. On promised Catalan
inputs, the recognizer reads only seventeen cells and performs a fixed
number of operations on O(log n)-bit integers.

## 3. An exact next-section clock

Let d(x)=min{t>=0: A^t x belongs to S}; in particular d=0 on S itself.
For the three matching cases,

    autonomous P_t:      d=451-t,
    response F_j(c):     d=15-j,           0<=j<=15,
                         d=c+481-j,       16<=j<30,
    drain (a,1^15):      d=a+450.                         (1)

For the later response states, finish 30-j response sweeps, drain c
units to reach U, then take 451 more sweeps to S. The other formulas
follow from the same trajectory decomposition. The finite affine table
has no other section pattern, and autonomous/drain states cannot lie
in S. Thus these are first-hit times, not merely times of some visit.

Away from S, d(Ax)=d(x)-1. At S, the known first return has duration
x_0+450, so d(Ax)=x_0+449. This supplies an independent local check of
the clock. Rejection means that the entire cycle misses S; no clock is
reported outside I_16.

The prefix formula does not give the full state A^d(x). Computing a
section endpoint, or following the induced permutation to its root,
remains additional work.

## 4. What this does to the counter-collision family

In the [joint-promise binary family](joint-counter-collisions.md), the
first block is either B_0 or B_1 and has mass sixteen. B_0=P_14. The
other block B_1 is absent from all 436 autonomous prefixes. Hence, for
every even n>=18 and every family word b,

    X_b in I_16  <=>  b_1=0.                             (2)

All accepted members have d=437. Membership in I_16 implies membership
in each smaller known suspension I_2,I_3,I_4,I_8: the sixteen-zero
section is contained in each smaller section. Thus imposing all these
section filters, erodibility, both colors, and the sector still leaves

    2^(floor(n/16)-1)

members with the same transition and pair histograms as the canonical
comparison. If exact prefix/suffix windows of lengths a,b are also
observed, fix the first block and all blocks touching either window.
The number of remaining free bits is

    f=max(0, floor((n-b)/16)-max(1,ceil(a/16))).          (3)

For a+b=o(n), this is still an exponential survivor bound. Arbitrary
nonlinear readouts and randomized cascades restricted to these data,
including all suspension flags and d, cannot distinguish this family.
Canonical acceptance at least 1-delta forces expected retention of at
least (1-delta)2^f. This counts survivors; it does not prove that the
retained words other than zero are all foreign. The canonical word 01
at width 32 remains a counterexample to that stronger claim.

The rejected half, with b_1=1, is uniformly foreign by (2). Adding the
section filter really does remove it, so it must not be counted as a
false-positive family after that filter is imposed.
