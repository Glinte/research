# A binary permutation between the period changes of a circular sweep

There is a common circular model for the [height columns](height-rows.md),
the [critical inverse sweep](ring-predecessors.md) and the [critical
box flow](orbit-lift-flow.md). It uses the same comparisons as the
[finite Fuss sweep](fuss-sweep.md).

**Theorem.** For every threshold k>=1 and circumference m there is
a permutation P of the binary m-words other than all ones, commuting
with rotation, with the following properties.

* The first positive binary return of a nonconstant binary input x is

      y = P(1 XOR difference(x)),      difference(x)_i = x_i XOR x_(i-1).

  Thus one cyclic difference accounts for *all* period losses. P can
  be nonlinear and comes with an integer duration.
* To lift a binary y, apply the inverse permutation to get b. At
  even zero count of b there are two lifts of y, complementary with
  the same supplied circumference. At odd zero count there is one
  lift up to phase with twice that circumference. Both the forward
  and backward duration are one plus the length of the same path.
* At k=1 this is the critical ring dynamics in contact coordinates.
  At k=2 the critical box return from e=difference(x), e nonconstant,
  takes exactly twice the duration t of the binary return from x.
  Its output is difference(y) **shifted left t**.
* For k=2 the levels 1,3,5,... of the singleton cycle tree can be
  computed using just these circular inverse lifts. The number of
  ranks is half the period in that tree. Longer trajectories between
  splits and doublings are unbranched.

The [algorithm](cyclic_fuss.py) includes the construction of P and
its inverse at any supplied point. Their evaluation can take many
sweeps. The permutation formula does not bound this work
subexponentially, and the original packed root has a fixed boundary.

## 1. Cyclic depths and the inverse rule

A profile is a circular word of m nonnegative integers of minimum
zero with x_i<=x_(i-1)+k. Regard the positions p_i=ki-x_i as defined
on the whole line, with p_(i+m)=p_i+km. There are exactly

    binom((k+1)m-1, m-1)

profiles. Indeed the gaps p_i-p_(i-1) form an arbitrary weak
composition of km into m parts. Recover x by integration and
subtracting the minimum.

Declare the all-zero profile an exit, without a successor. For any
other x start at a strict drop and form v=G x by

    v_i = x_i          if x_i < x_(i-1),
          v_(i-1)+k    if x_i = x_(i-1) or x_(i+1)=x_i+k,
          x_i-1        otherwise.                                  (1)

Conditions are in priority order. A drop into zero occurs somewhere,
so the result has minimum zero. Positions are ordered by the usual
one-step bound and the copy criterion of the finite scan. Equivalently
one can cut at a drop into zero and use the finite sweep. The first
rank is then fixed and the next copy test across the cut is false
because x_0=0. This explains the choice of exit for the sole word
without a drop.

For an output v let the starts c be the indices with v_c unequal
to v_(c-1)+k. They are the starts of the distinct position runs.
At a start, x_c=v_c+e_c for a bit e_c. If a,c are successive
starts, then

    e_c = [v_c >= v_a+e_a],
    x_i = max(v_a+e_a, v_c+e_c-k(c-i))          for a<i<c.          (2)

These are the [run inversion equations](fuss-sweep.md#1-inverting-the-scan)
with no endpoint convention needed. To check sufficiency, in positions
the intervening inputs are min(p_a+k(i-a),p_c). For e_c=0 the
gap before c exceeds k. For e_c=1 it is less than k, and p_(c+1)
is strictly larger than p_c because the next output run has strictly
larger position than p_c+1. All intervening indices copy. Thus each
consistent closing bit produces exactly one preimage.

When the start values are not all equal, a strict change resets the
bit, giving a unique closing assignment. There is a descent of start
values into zero, so the input is normalized. Otherwise every start
has value zero and each step of (2) flips its bit. Call these outputs
**saturated**. Their preimages are exactly binary profiles constant
on each run, alternating values between runs. Even run count gives
two preimages and odd run count gives none on this circumference.
Two copies then give two complementary preimages exchanged by a
one-copy rotation. Conversely any nonconstant binary x gives a
saturated output with starts precisely at changes of x. This includes
k=1. In every case the output word fixes the preimage period up to
a factor of two by rotation equivariance.

## 2. A permutation with lengths

Mark the starts in a saturated profile by zeros and other positions
by ones. A binary word b with a zero specifies this profile uniquely,
by writing k times the distance from the last zero. Start there and
run (1) until a binary profile is found, allowing duration zero.
Record that profile as P(b), and the number of steps as h(b).

Every nonbinary vertex has a successor. Every nonsaturated vertex
has a unique predecessor. A path from a saturated vertex stops
before crossing any other saturated vertex, because all predecessors
of the latter are binary. A loop before stopping would therefore
contradict predecessor uniqueness at the entry into the loop.
Reading backwards from a binary vertex proves the inverse assertion
by the same argument. In particular P is a permutation, h is
finite, and the h(b)+1 vertices on these paths are pairwise disjoint
over all b. Any vertices left over belong to cycles avoiding both
sections. Thus

    sum_b (1+h(b)) <= binom((k+1)m-1, m-1).                        (3)

Starting at a nonconstant binary x, the first step of G gives
the profile of b=1 XOR difference(x). This proves the claimed return
and t=1+h(b). P preserves primitive period including for repeated
inputs, since (1) and the first-hit test respect repetition.
If x has primitive period m, its difference has smaller period
precisely when m is even and the second half complements the first.
Indeed any translation fixing the difference either fixes or
complements x. In the latter case the primitive period of the
difference is exactly m/2. This also proves the lifting assertions
including when the binary target is the all-zero exit.

## 3. Contact conjugacy on a circle

For mass equal to width choose a cut at a minimum of the integrated
occupancy minus one. Apply the [contact conjugator](reflection-bridge.md)
C to the Catalan word and restore the old origin. Here C means the
factorwise map called F in equation (5) there. It preserves all
balanced cuts and acts separately between them, so the choice of
minimum is immaterial. The same holds for its inverse. In particular
this is a bijection on labelled words, commuting with rotation.

Write I for the physical inverse ring rule. On every nonconstant
word there is a cut entering the minimum by a strict descent.
Immediately before this cut the cell is zero. At that cut the
ring step I is the finite inverse. The boundary flux is zero and
the finite terminal rule agrees. In the image under C the final
cell is still zero by the preserved prime factorization. The finite
conjugacy sends I to the ordinary forward gates in decreasing order.
This is exactly G at k=1 in the particle depths of the image. Indeed
the last particle avoids the last site and this is a drop into
zero across the chosen cut. Converting back to labelled ranks
preserves the cut since mass equals length between minima. This
proves conjugacy until the all-one exit. For ordinary ring dynamics
one can give that exit its self-loop.

For k=2 take the words whose C image has positions in duplicated
pairs, with zero-based rank 2i the first of a pair. This has to hold
across the labelled origin too. Such a word gives precisely one
cyclic depth profile x, with positions 2i-x_i repeated twice.
For nonzero x the two successive decreasing scans give the
duplicated positions for G x. Indeed cut at a drop into zero and
use [duplication](orbit-lift-diagonal.md). In the second scan the
first position of the final pair was at most 2m-3 before the first
scan, so the second position still avoids the last site. Both
scans are legitimate circular scans at this same cut. Thus two
steps of I correspond to one G.

The [threshold crossing formulas](height-particles.md) give the
height at each cut in these contact coordinates and a direct
inverse using clipped lifts at fixed circumference.

## 4. The binary box calculation

Use S for a one-site left shift of physical cells or a one-index
left shift on words of boxes, as determined by the argument.
Let z(e) have boxes (1-e_i,e_i). Shift its physical expansion by
one cell to the left. The successive pairs become

    (1+e_i, 1-e_(i+1)).

For e with at least one one, the 1s mark the beginnings of
primes of the form (2,1,...,1,0) having even length. The
contact conjugator sends each such prime to one packed pile,
since a decreasing scan on all ones gives the packed pile.
Hence its k=2 code is saturated with starts exactly at e_i=1.
By bijectivity every such saturated word is recognized this way.

The box update on physical words is S I. Therefore after two
ticks the circular code has undergone S G. Starting with
e=difference(x), its code is G x. The next saturated profile
of that code before spatial shift is G y at the first positive
binary return y of x, since a predecessor of a saturated profile
is always binary. A nonconstant e excludes y=0. The return is
therefore at tick 2t with shift by t boxes. No odd tick intervenes
by the [critical parity proof](orbit-lift-flow.md#5-the-critical-binary-return).
The excluded all-one e has a one-tick return to the all-zero
box word and the corresponding alternating x exits in one G step.

## 5. The erasure tree

At k=1 or 2, put k units on each circular site ki-x_i, and take
the integrated heights before each cell, normalized to minimum
zero. Denote the resulting column by L(x). For H the local
[height-column predecessor](height-rows.md) one has

    H^k L(x) = S^k L(G x).                                        (4)

In fact if a is a column and c_s=1+a_(s+1)-a_s, process c by
the decreasing scan. With b=H a, the left output at gate s is
u_s=1+b_s-a_s. On reading c_s from right to left this is zero
for c_s=0, one plus u_(s+1) for c_s=1, and c_s-1 otherwise,
by the defining recursion of H. The finalized right output is
c_s+u_(s+1)-u_s=1+b_(s+1)-b_s. It is at site s+1, giving
the one-site shift. This proves (4) by the same scans as above.

For k=1 all normalized columns occur. For k=2 one gets precisely
the columns with parity equal to their index, since the increments
are odd and there is a minimum at an even cut. Conversely these
conditions give even occupancies and a cut at which the first
rank is even. This is the parity condition at odd levels of
the singleton tree. Its first column (0,1) comes from x=(0).
The two-step lifts in (4) therefore give exactly the possible
next odd columns, up to rotating the origin to undo the displayed
shift. A repeated length in ranks gives the same repetition in
the columns with twice that primitive length, since a period
of a column must preserve parity and transport its mass of
one unit per cell on average.

## Verification

Run `python3 -m unittest test_cyclic_fuss`. The [tests](test_cyclic_fuss.py)
compare complete predecessor sets for five thresholds, including
the doubled case, and check the permutation with its duration in
both directions. They also verify (4), the independent inverse
ring update on every critical word through width eight, and
the box return with its exact output phase through eight boxes.
