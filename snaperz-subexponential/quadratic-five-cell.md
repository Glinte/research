# A modular first return with quadratic five-cell periods

The width-four boundary classification extends to a five-cell family
with arbitrarily many return states. Its induced map is addition by
two on an integer circle, with two exceptional elapsed-time weights.
This gives exact periods, membership, long powers and terminal-one
counts in polynomial work in binary mass and time. No list of the
circle's points, physical states or head-one returns is constructed.

For P(a,b)=(1,1,a,1,b), a>=2,b>=0, put M=a+b+3. If M is odd, all
these P states belong to one ordinary cycle of primitive period

    p = M^2+M-19,               M>=5 odd.                (1)

If M is even, they split into two cycles, according to a's parity:

    a even: p = (M^2+2M-14)/2,
    a odd:  p = (M^2-24)/2,      M>=6 even.              (2)

Their union always has M^2+M-19 ordinary states and 4(M-4) head-one
section states. Thus the bounded section list that solved width four
does fail here, but its replacement still has a short arithmetic
description. This is an exact reduction of an unbounded return
calculation, not a fit to observed period values.

Implementation: [quadratic_five_cell.py](quadratic_five_cell.py), using
the saturated head-one excursion helpers in
[four_cell_dynamics.py](four_cell_dynamics.py).

## 1. The actual first return to P

Let T be the head-one return on tails: (1,z) maps to (1,Tz) after
z_0+1 ordinary sweeps. Write p(a,b)=(1,a,1,b), so P(a,b)=(1,p(a,b)).
The complete first-return table is:

| Entrance | Next P parameters | Sweeps | T returns | Terminal-one visits |
| --- | --- | ---: | ---: | ---: |
| a>=2, b>=2 | (a+2,b-2) | a+b+7 | 4 | 2+[b>=4] |
| a>=2, b=1 | (2,a-1) | 2a+13 | 6 | 3+[a>=3] |
| a>=3, b=0 | (3,a-3) | a+3 | 2 | 2+[a>=5] |
| a=2, b=0 | (2,0) | 11 | 4 | 2 |

The times count ordinary physical sweeps. Terminal-one visits count
pre-sweep states and exclude the endpoint. They remain indicators,
not sums of occupancies, on these unrestricted mass shells.

### Explicit paths prove the table

For a>=3,b>=2 the four successive tail states are

    (1,a,1,b)
    (a,0,b+2,0)
    (1,b+1,3,a-3)
    (b+1,0,2,a-1)
    (1,a+2,1,b-2).                                      (3)

For a=2,b>=2, replace the middle state in (3) by (1,b+1,0,2).
All other displayed expressions remain valid. Their clocks are
2,a+1,2,b+2, totaling a+b+7.

For a>=3,b=1 the six-step path is

    (1,a,1,1)
    (a,0,3,0)
    (1,2,3,a-3)
    (2,0,2,a-1)
    (1,a+2,0,0)
    (a+2,0,1,0)
    (1,2,1,a-1).                                        (4)

At a=2 replace the third displayed state by (1,2,0,2).
The clocks sum to 2+(a+1)+2+3+2+(a+3)=2a+13.
For a>=3,b=0 the two-step path is

    (1,a,1,0) -> (a,0,2,0) -> (1,3,1,a-3).              (5)

Finally p(2,0) follows (2,0,2,0), (1,3,0,0), (3,0,1,0),
and returns to itself, with clocks 2,3,2,4.

Each arrow follows by substituting into Tz=J^z_0 A(0,z_tail).
Only three injections are ever explicit; the rest increment the last
cell. Hence these are universal identities in a,b, not finite tests.
No intermediate tail has both first and third coordinate one with
second coordinate at least two. Between T returns the outer head is
greater than one. These two facts prove that every path is the first
positive physical return to P, not merely a later visit.

For the readout, evaluate the first min(z_0+1,4) terminal bits of each
T excursion. Its only possible later one is at time five, occurring
when z_0>=5. For (3), these contributions sum to

    1+[a>=5]+[a in {3,4}]+[a=2]+[b>=4]
      = 2+[b>=4].

For (4) at a>=3 they sum to 3+[a>=5]+[a in {3,4}]=4;
the a=2 path gives three. Path (5) gives 2+[a>=5], and the last
exception gives two. This proves the full endpoint/clock/readout table.

## 2. Rotation of an integer index, with two clock defects

Put s=a+b=M-3, q=s-1 and j=a-2. For s>=3 the table becomes

    j -> j+2 mod q,          0<=j<q.                    (6)

All ordinary return weights equal s+7 except

    j=q-2: weight 2s+11,      j=q-1: weight s+3.         (7)

Their T-step weights are respectively 6 and 2, instead of 4.
If q is odd there is one index cycle; if q is even there are two,
with even and odd j. Summing (7) on these cycles gives (1)--(2).
The s=2 exceptional state has period eleven, agreeing with (1).
The first-return proof establishes primitivity of these periods.

This also proves that the whole union contains M^2+M-19 physical
states and 4(M-4) T-section states. It is not necessary to enumerate
either collection to use the formulas.

## 3. Count clock and observation defects arithmetically

For a chosen index orbit start at j_0=0, or j_0=1 for the odd-index
cycle when q is even. Let N_c(k) count occurrences of residue c among
j_0,j_0+2,...,j_0+2(k-1) modulo q. With g=gcd(2,q) and l=q/g,
this count is zero if c-j_0 is not divisible by g. Otherwise compute

    t_0 = ((c-j_0)/g)*(2/g)^(-1) mod l,
    N_c(k) = 0                        if k<=t_0;
             1+floor((k-1-t_0)/l)     otherwise.         (8)

At l=1 use t_0=0. Thus the elapsed clock to the k-th P return is

    C(k)=k(s+7)+(s+4)N_(q-2)(k)-4N_(q-1)(k).           (9)

There is no loop over k. For s=2 use C(k)=11k separately.

Likewise the terminal-one count to that return is

    V(k)=3k
       + [s>=4](N_(q-2)(k)-N_(q-3)(k))
       - [s>=5]N_(q-4)(k)
       - [s<=4]N_(q-1)(k),               s>=3,           (10)

and V(k)=2k at s=2. This is exactly the readout table expressed as
a constant number of exceptional residues. Over a complete cycle,
odd M gives 3M-13 visits. At even M the even-a cycle has
3(M-4)/2 visits and the odd-a cycle has one fewer.

## 4. Random access and membership without listing return states

Reduce a supplied time modulo the proved primitive period. Every clock
weight is positive, so binary search using (9) finds the containing P
excursion in O(log M) queries. Construct its P(a,b) state from (6).
That excursion has at most six T returns. Their exact durations locate
the remaining time, and saturated injection evaluates the interior
state. Formula (10), followed by at most six bounded-work observation
queries, gives any prefix terminal count. Subtract two prefixes for an
arbitrary interval; complete laps contribute their exact count.

To locate an arbitrary five-cell state, first normalize its positive
head to one with saturated injection. Check at most six subsequent
T returns for a P state. Every state in the constructed cycle union
passes this test, since its P excursions have at most six T returns.
Conversely, reaching P proves membership: the ordinary dynamics is a
permutation and the P return table already closes. No outside transient
can enter one of these cycles. Subtract the computed normalization time
from the P state's arithmetic phase to locate the original input.

The canonical orbit name is (s,j mod gcd(2,q)). Equal names decide
membership, and phase differences give least connecting times. Only
O(1) section transitions and O(log M) arithmetic clock queries are
needed; all integer bit sizes are polynomial in the input bit lengths.
The implementation does not construct a period-sized or mass-sized
table. Its work ledger separates gate evaluations from clock queries.

## 5. Scope and checks

This is a new closed boundary reduction beyond the rotation chamber,
including an unbounded number of changed gate branches and exact clock
inversion. It is related to the earlier guarded affine-repeat work,
but here a uniform first-return theorem and modular coordinate replace
numeric motif discovery and residue-class fitting.

The width is fixed at five. Its only canonical-mass case M=5 is the
period-eleven foreign cycle; the canonical root has period thirteen.
Thus (1) is not a formula for the canonical p_M. An unbounded-width
extension still needs a proved smaller-map family and cost bound.

The later [complete five-cell theorem](five-cell-dynamics.md) establishes
that this family is the entire superlinear-period exception at width
five. Every other cycle reduces to smaller dynamics or at most six
head-one returns. That completeness result supplies a solver for all
five-cell states, while leaving the growing-width question open.

Six tests verify all macro branches over a parameter grid, every phase
of complete small cycles, exact membership on full small mass shells,
clock/count prefixes, and 201-digit parameters with 1001-digit times.
Large tests use an independent 1000-sweep interval and adjacent-state
checks; they never replay the quadratic period.

The [combined audit](boundary_rotation_audit.py), saved in
[results/boundary-rotation.json](results/boundary-rotation.json), verifies
6399 first-return calculations by 566436 literal sweeps. It then checks
144 complete quadratic-family cycles at every mass 5,...,100, requiring
341536 reference sweeps, with 22686 phase/address checks and 432 partial
count queries. Membership tests on full five-cell mass shells accept
exactly the 1364 expected states and reject all 18859 others.

The binary controls use 1001-bit masses and 5001-bit elapsed times;
their periods have 2001,2000,2000 bits. Together with five large four-cell
controls, all construction, power and membership queries use 1196 local
gates, 24038 clock queries and 48157 residue queries. The three independent
1000-sweep reference intervals are charged separately. No mass-sized
collection is constructed. All ten source hashes verify and all 69
related tests pass.

```sh
python -m unittest test_quadratic_five_cell -q
python boundary_rotation_audit.py
```
