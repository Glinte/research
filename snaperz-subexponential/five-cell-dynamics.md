# Complete five-cell dynamics at arbitrary binary mass

Every nonnegative state of width at most five now has exact orbit
membership, phase, primitive period, long powers and terminal-one counts
in polynomial time in the bit lengths of its mass and the supplied time.
The constructor uses at most six head-one returns. It never enumerates
a mass-sized section or a physical period.

The new result is completeness: the previously solved quadratic family
contains every five-cell cycle with superlinear period. All remaining
cycles reduce to smaller systems or at most six section states. This
is a fixed-width theorem, not a subexponential canonical algorithm as
the width grows.

Implementation: [five_cell_dynamics.py](five_cell_dynamics.py).
The finite exact symbolic proof is in
[five_cell_certificate.py](five_cell_certificate.py).

## 1. An exhaustive section theorem

Remove leading zeroes, which remain fixed. A positive-head state
(h,v) reaches (1,z) after h-1 sweeps, where z=J^(h-1)v. The existing
[saturated injection algorithm](binary-mass-retiming.md) computes this
with a bounded number of gates at fixed width, even for binary h.

Write z=(a,b,c,d). Its head-one first return is

    T(z)=J^a A_4(0,b,c,d),          clock a+1.

Let (u,v,w)=A_3(b,c,d) and (V,W)=A_2(v,w). Then

| Condition | T(a,b,c,d) |
| --- | --- |
| a=0 | (0,u,v,w) |
| a=1 | (u+1,0,V,W) |
| a=2 | (u+1,V+1,0,W) |
| a>=3 | (u+1,V+1,W+1,a-3) |

For the proof, A_4(0,b,c,d)=(0,u,v,w). Its first three injections are
(u+1,0,V,W), (u+1,V+1,0,W), and (u+1,V+1,W+1,0).
Every subsequent injection increments the last coordinate. This proves
the table on the entire nonnegative domain. At positive a it also gives
T=E_4 (id x A_3), connecting the ordinary return problem with the solved
[four-cell exchange map](four-cell-exchange.md).

**Section classification.** Exactly one of the following descriptions
applies to an orbit:

1. a=0. The head-one tail evolves as (0,A_3(b,c,d)), with unit clock.
2. a=1,b=0. It evolves as (1,0,A_2^2(c,d)), with clock two.
3. The orbit meets P={(1,b,1,d): b>=2}. From any of its section states,
   the next P state is reached in at most five T steps. This is precisely
   the already solved [quadratic five-cell family](quadratic-five-cell.md).
4. The section cycle has primitive length in {1,2,3,4,6}. Its physical
   period is at most M+9, where M=1+a+b+c+d.

The first two pieces are invariant. The quadratic first-return theorem
already proves closure of the third. Invertibility prevents entry into
these invariant cycles from a different cycle. The remaining claim is
the following finite symbolic calculation, which also proves that no
other piece is missing.

## 2. A 73-case symbolic certificate, including the infinite tails

Every coordinate expression in the table is either an original coordinate
plus a constant or a constant. Gate conditions are interval tests on one
such expression. Consequently, symbolic execution partitions the domain
into Cartesian products of integer intervals; it needs no approximation
or bound on mass.

Starting from [0,infinity)^4, split at each actual gate condition and
stop when the state enters one of the three named sections or returns
identically to the initial state. The resulting certificate has:

| Certified claim | Number of boxes |
| --- | ---: |
| a=0 initially | 1 |
| a=1,b=0 initially | 1 |
| P reached in 0,1,2,3,4,5 steps | 1,2,3,3,2,2 |
| T^2 z=z | 7 |
| T^3 z=z | 9 |
| T^4 z=z | 27 |
| T^6 z=z | 15 |

The independent checking pass verifies:

* The 73 boxes partition the whole nonnegative integer domain. The
  interval endpoints induce 480 Cartesian atoms, including unbounded
  atoms. Each atom belongs to exactly one box.
* On each box, every step follows a uniquely determined gate branch.
  Expressions are retained symbolically, so distinct unbounded input
  coordinates cannot accidentally be identified by a numerical sample.
* The asserted entrance or return is an identity on that entire box.
* For each short return of length k, its clock sum
  sum_(0<=t<k)((T^t z)_0+1) is at most M+9. This is a linear inequality
  on the box, checked at the appropriate finite endpoints; a positive
  coefficient in an unbounded direction would fail the check.

No return box asserts primitivity: special equalities between parameters
can shorten a cycle. Since the claimed return lengths are 2,3,4,6, the
primitive section lengths divide one of those numbers. The runtime
constructor detects the actual first return within six steps.

This is a computer-assisted proof by exact integer interval arithmetic,
not extrapolation from finitely many mass shells. The checker can be
rerun with `python five_cell_certificate.py`; malformed coverage and
false return claims are also tested for rejection.

## 3. Exact addresses, clocks and observations

The a=0 piece is the ordinary three-cell solver behind the fixed prefix
(1,0). The a=1,b=0 piece is a product: the first three physical cells
alternate (1,1,0) and (2,0,0), while the last pair evolves by A_2 on
every sweep. If c=0 the pair is fixed and the period is two.
Otherwise put m=c+d>0. The primitive period is lcm(2,m). A cycle is
specified by m and the pair phase modulo gcd(2,m). A two-modulus Chinese
remainder calculation gives the address of any input; the terminal-one
count is one residue count modulo m (zero when m=1).

For the quadratic piece, the existing modular constructor, clock
inversion and observation formulas apply unchanged. The bounded entrance
search supplies its phase after subtracting the exact entrance clock.

For the remaining piece, store its at most six section tails. Rotate
them to start at the lexicographically least tail, and store their
clock and terminal-count prefix sums. These give a canonical orbit name
and time coordinate. Locate a supplied time in one of six excursions;
saturated injection constructs the interior state, and the existing
four-cell tail observation helper counts its terminal-one visits.
Its only possible late visit is at time five, so large clocks do not
require a long readout scan.

Finally subtract the initial h-1 normalization clock. Two states share
an orbit exactly when their canonical names agree; the difference of
their phases is the least nonnegative connecting time. Complete laps
and residual prefix differences count any interval of terminal-one
observations, including its parity.

Constructor work is a constant number of gate operations on binary
integers. Long-time queries use O(log(M+1)) arithmetic clock queries in
the quadratic case and a constant number otherwise, plus arithmetic on
the supplied time. All intermediate integer lengths are polynomial in
log(M+1)+log(t+1); no iterate is treated as an unpaid oracle.

## 4. The quadratic family is the entire long-period exception

Outside that family, the preceding partition gives

    p <= B(M) := max(M+9, 2M-4).

Leading-zero states use the width-four bound M+6. The zero section uses
width three, and the pair product has period at most 2(M-2). These are
all covered by B(M), including the small fixed cases.

For every M>=7 both quadratic-family periods (when there are two) exceed
B(M). Therefore the number of five-cell mass-M states whose primitive
period exceeds B(M) is exactly

    M^2+M-19.

Out of all binom(M+4,4) states this is asymptotic to 24/M^2. Thus a rare
boundary family accounts for every superlinear period, while still
having a complete arithmetic solution.

The maximum primitive period over the entire five-cell mass shell is

    M^2+M-19                    for odd M>=7,
    (M^2+2M-14)/2               for even M>=6.

These upper bounds are attained by the known quadratic cycles. At
M=0,1,2,3,4,5 the maxima are respectively 1,1,2,5,6,13, as certified
by complete finite enumeration. In particular the canonical five-cell
period thirteen is included, although it is outside the quadratic family.

## 5. Scope and validation

Five tests verify the symbolic partition and rejection checks; compare
the saturated transition against the independent injection-based helper
on 2401 inputs; enumerate complete small mass shells with every phase
and prefix count; and exercise all 73 symbolic boxes with 401-bit-scale
parameters and a 2001-bit time. The latter checks use independent
80-sweep intervals after the large jump, not full-period replay.

The [full audit](five_cell_audit.py), saved in
[results/five-cell-dynamics.json](results/five-cell-dynamics.json),
enumerates every five-cell state at masses 0 through 32: 435897 states
and 14007 cycles. Every period, address, reconstructed state and terminal
prefix agrees with independent gate replay. The census also checks the
maximum-period formula and the complete quadratic exception. The reference
uses 435897 sweeps and 1743588 gates; constructor and query work is
recorded separately. Constructors use at most six section transitions
and at most 111 local gates on these inputs.

Another 77 controls cover all certificate boxes and four additional
large-head inputs. Masses reach 1004 bits, periods 2006 bits, and the
elapsed time 5001 bits. Independent predecessor and 128-sweep interval
checks use 9933 sweeps and 39732 gates. No large orbit is enumerated.
All nine source hashes verify, and all 21 related tests pass.

This supplies a complete arithmetic base case one dimension beyond the
previous solver. It supports the search for a larger induced-map family,
but does not establish closure as width grows. The main canonical
subexponential counting problem remains open.

```sh
python -m unittest test_five_cell_dynamics -q
python five_cell_certificate.py
python five_cell_audit.py
```
