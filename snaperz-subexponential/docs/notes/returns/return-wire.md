# Prescribing the durations of consecutive section visits

In the [arithmetic family](../../../arithmetic-induction-closure.md) write

    F = P_d A^q E,         W(x) = d+q+x_0.

Here P_d sweeps the tail d times, keeping the head fixed. E(a,z)
starts from (0,z) and applies J(v)=A(v+e_0) exactly a times.
Let c=d+q, with d and q arbitrary nonnegative integers.

**Theorem.** For any list of r>=1 integers t_j>=4, let
T=sum_j(c+t_j). At every width m>=8+3T-4r one can construct a
Catalan x satisfying

    W(F^(-j) x) = c+t_j      for 1<=j<=r.                 (1)

The constructor simply writes down m integers. Thus a single formula
for a return permutation need not make its sequence of clock weights
simple. There are also [consequences for interval maps](return-intervals.md)
in arbitrary state orderings.

In particular, at c=466, d=31 these are actual successive durations
on the sixteen-zero section. At even physical width and with all t_j
even, the input can simultaneously be in the native even sectors,
with the two root colors zero. The construction makes no assertion
of erodibility or of membership in the canonical orbit.

## Inverse of the exchange

Given a nonempty Catalan word v, take t equal to the length of its
initial positive run. Apply the inverse injection

    v <- I(v) - e_0

t times. It ends with head zero. In fact one inverse sweep shortens
an initial run of length at least two by one and increments the head.
This includes the all-one case, by the inert extra zero at the end.
The subtraction restores the old head. From a run of length one
the inverse sweep sets the head to one, so subtraction gives zero.
Replacing that zero by t now gives the inverse of E. This is also
valid at width one. The [inverse routine](../../../return_wire.py) computes
F^(-1) by the tail inverse sweeps, the full inverse sweeps and this
exchange inverse.

## A train of separated zeros

Set x_0=4, x_1=4+p and x_i=3 for 2<=i<=T+1, where
p=m-(8+3T-4r). At each partial sum h of c+t_j, replace the two cells
at h,h+1 by 0,2. Pad by zeros to width m. The mass is now m, and
all prefix inequalities hold since each special zero is preceded
by a cell of at least two and the final padding consumes exactly
the outstanding surplus.

We show why the first special zero at h=c+t is consumed at the
first inverse return and the others have their indices reduced
by h. Maintain the following assumptions on the current prefix.

* The head is a>=4, and the next cell is at least two.
* In the rest of the prefix the zeros are at the indicated indices.
  Each nonzero site carries its value as label, plus one if it
  follows a zero. All these labels are at least two.

Use the [local inverse rule](../../../ring-transport.md) at interior sites.
A zero with positive neighbors acts by (u,0,v) to (0,u-1,v+1).
The left-moving zeros stay at least four apart. Positive sites
outside the triples with two positive neighbors stay unchanged.
In particular the adjusted labels remain at least two. Only the
first two sites need special treatment.

1. In the d inverse sweeps on the tail, the first zero stays at
   index at least q+t>=4. Site one increases each time, site zero
   stays fixed.
2. In the q full inverse sweeps the first zero stays at index at
   least t>=4. The head increases to a+q. Site one stays positive.
3. At this point the initial run has exactly t cells. Take t
   inverse injections. Until the last one the head is restored
   to a+q and the first zero moves to site one. At the final step
   the head becomes zero, and site one receives a+q-1>=3.
   Restore the head to t to finish the exchange inverse.

All assertions only need the known prefix. The interior calculation
can discard one rightmost site per inverse sweep by the radius-one
formula. It starts with sites through T+1, so at the end it still
has sites through T+1-h. This proves induction on the remaining
zeros, and shows that the new head is exactly t as required by (1).

## Physical even sectors

Set d=31, q=435, m=n-16. The [physical section](../../../section-prefix-recognizer.md)
uses the decoder

    D(x) = (16+x_0) || 0^16 || I^15(x[1:]).

With even n and t_j the padding parameter p is even. Each special
zero has even index. The tail x[1:] begins with an even positive
cell and its subsequent pairs are odd-odd or zero-even. Its mass
is m-4. Removing its last three zeros leaves a staggered Catalan
word of this even width. Inverse sweeps on the shortened word
preserve the three padding zeros when they are put back, since
an isolated Catalan terminal is zero or one.

Fifteen inverse sweeps therefore give an aligned word followed by
these zeros, using the [even-sector exchange](../../../defect-front.md).
The physical word D(x) is staggered, with even head 20 and sixteen
zeros. All earlier section states are on the same orbit and meet
the same sector and color restrictions. For instance the 64
choices 4,6,...,130 at each letter give 64^r different histories
at every even n>=1784r+24.

Run `python -m unittest test_return_wire` to test arbitrary small
parameters against the forward permutation, multiple prescribed
returns, both rank scans, and a complete three-excursion physical
check using the ordinary inverse gates.
