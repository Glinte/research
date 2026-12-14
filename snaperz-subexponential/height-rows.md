# Local reconstruction of earlier phases on the height cycles

Let T be the [triangular height update](height-queue.md). On a T
cycle write a column in phase order s, so a_s is the height at one
fixed coordinate i after s iterations. The initial column is zero.
All positive levels have minimum zero, and

    a_(s+1) >= a_s-1.

There is a direct inverse in the coordinate direction. With b the
column at i-1, write H a = b. Its rule is

    b_s = b_(s+1)+1                     on a flat step of a,
          a_(s+1)-[a_(s+1)>a_s]         otherwise.             (1)

Read cyclically, even when b has a smaller period. In particular
one can run toward earlier levels with no choices. Here are bounds
on the necessary lookahead.

**Theorem.** A block of 2t successive heights at level t>=1
determines the whole T state at the first phase of the block. More
locally, a block of length 2g+h+1 at any level t>=g recovers the
entry g levels earlier if its height is at most h.

Suppose the levels *after* doublings on a branch are
m_1=1,m_2,... . At level m_j every entry is a bit. For i<=j
the block of 2(m_j-m_i)+2 bits beginning at any phase s determines
the bits at that same phase at levels m_i through m_j in the list.
With uniform s these j-i+1 recovered bits are independent and fair.
For i>=2 even **m_j-m_i+1 paired bits** suffice, sampling the
starting phase uniformly among odd phases.

This is an information requirement on the columns at a closely
spaced series of doublings. For instance, suppose that along a
family of branches the length-L blocks of those paired columns
lie in a set of size 2^o(L) uniformly in j. Then m_j/j tends to
infinity uniformly. This condition is sufficient for
subexponential singleton powers as a function of the bit horizon.
It has not been proved. Neither a subexponential ordinary period
nor a subexponential algorithm for it is implied by the theorem.

## 1. Cyclic column rule

On any step of T, a_s decreases exactly when a_s=b_s+1,
and then by one. In particular b_s is a falling entry of b
exactly when the first case of the triangular rule is used for
a_(s+1). The two cases give

    a_(s+1) = min(a_s,b_s)               if b_(s+1)=b_s-1,
              b_s+1-[a_s=b_s+1]          otherwise.            (2)

If b_s falls while a_s stays fixed, then b_s=b_(s+1)+1.
The second case never gives a flat step in a. On a drop of a
one has b_s=a_(s+1), and on a rise b_s=a_(s+1)-1. These prove
(1). A constant a would require b to fall forever. At a zero
of b, a_s is at most one and (2) flips it, proving minimum zero
by induction.

Conversely apply (1) to any nonconstant cyclic column of minimum
zero with drops of at most one. A change exists, so it suffices
to start there and scan backward once. This gives nonnegative
b with a zero at a drop to zero. At each step b_s>=a_s-1.
On a change b_s<=a_(s+1), hence b_(s+1)>=b_s-1 there, and
on a flat step this is equality by construction. On a rise in
a one even has b_(s+1)>=b_s. These observations verify (2).

## 2. Forward lifting

Call b saturated if every positive entry drops immediately. For
saturated b the admissible a entries are all binary. Indeed at
a zero of b the update flips a, and on the subsequent positive
entries it preserves that bit. An odd number of zeros gives a
doubled period with complementary halves. An even number gives
two lifts with unchanged period. If b is unsaturated, some
positive entry does not fall. The update there always gives a
positive value. Consequently a cannot be binary, since a
nonconstant binary column has a predecessor by (1) consisting
of descending runs down to zero.

For uniqueness in this last case, follow both possible bits at
one zero of b. While b falls, two distinct candidate values
must remain 0 and 1 or coalesce. At a positive nonfall both
give b_s+1. Repeating the resulting circuit gives the unique lift.
This also allows starting anywhere with a_s=0, passing once
through b, and running again from the output. For saturation the
same procedure with both possible starts gives both lifts or one
double. The period is the stated one since (1) commutes with
phase shifts. Thus this algorithm lifts using just a single
integer column. It agrees in period and multiplicity with the
[singleton bit lifts](queue-cycles.md) by the two delayed inverses,
which respect projection up to a shift.

At odd levels, a pair of predecessor steps is a
[cyclic particle sweep](cyclic-fuss.md). The same sweep with
[one extra site](height-particles.md#the-ordinary-boundary-in-the-height-sweep)
implements the ordinary even-width count.

## 3. Short right windows

To evaluate b_s, stop at the first change from a_(s+r) to
a_(s+r+1). Then

    b_s = r + a_(s+r+1) - [a_(s+r+1)>a_(s+r)].

Every inspected a_(s+u) satisfies u+a_(s+u)<=b_s+2. Indeed
the final inspected entry satisfies the inequality by the formula.
The earlier values all equal a_(s+r), at most a_(s+r+1)+1.
Iterate this bound to recover an entry h at distance g using
only positions s through s+2g+h. The rule need not know h.
A finite scan can simply discard the last unfinished constant run
after each level. The [implementation](height_rows.py) does this
in quadratic time in the window length.

At level t-g all heights are at most t-g, so for g=0,...,t-1
the final index is at most s+2t-1. Supply level zero for free.
For the doubling bits use h=1 instead. They are fair and independent
since at each doubling the two phases over every old phase have
opposite bits at the new level.

## 4. Pairing in the phase coordinate

Orient the first binary column 0,1. Every odd-level column has
entry of parity s at phase s. To prove this by induction suppose
b has this property, let a be the next column and c the one
after a. Column a cannot be saturated, because a jump up in
a saturated column gives two equal consecutive entries in its
predecessor by (1). Thus c is unique.

Start at a phase with a_s=0 and set c_s=s mod 2. Maintain these
two properties.

* c_s has the parity of b_s.
* Either a_s=c_s-1, or a_s>=c_s and they have the same parity.

In the first case c drops to a_s. The next a is a_s-1, a_s,
or b_s+1 with b_s>=a_s, and all three choices maintain the
properties. In the second case a cannot fall since a_s and b_s
have the same parity. Thus c increases to a_s+1, and the next
a is a_s or b_s+1 with b_s>=a_s. This maintains both properties
again. Returning to the starting phase restores the only allowed
value of c there, proving the induction.

Hence doubling after the first can occur only over an odd level.
On such a saturated column every zero occurs at an even phase.
The binary lift therefore has equal entries at 2s+1 and 2s+2.
Restricting to odd phases fixes the first doubling bit and leaves
every other doubling bit independent and fair, which proves the
paired assertion.

Run `python -m unittest test_height_rows`. Tests include arbitrary
short cyclic inputs of height at most three, the T update through
500 levels on each of two paths, a cross-check of the first split
and unequal period branches, and reconstruction of the independent
bits through level 650.

## 5. A stationary law forced by exponential growth

Here is a necessary condition on **all** branches, allowing even
the choice of branch to depend on the target level. Use base-two
Shannon entropy. A marker is the binary level immediately after
a doubling, excluding level one.

**Proposition.** Suppose some sequence of finite branches through
levels n tending to infinity has at least λn markers, with λ>0.
Then there is a random two-sided array of heights X_i(s), with
integer levels i and phases s, and random marker locations
...<M_(-1)<M_0=0<M_1<..., all even. Write D for their gap sequence.
It has the following properties.

* The law is invariant under a phase step and under recentering at
  the next marker. The mean gap g satisfies g≤1/λ.
* The update is T, with (1) on nonconstant columns or locally up
  to a change. Every marker column is binary and the column just
  before it is saturated. All odd levels have the same parity at
  each phase, alternating between phases.
* At any fixed phase, each marker bit is fair and independent of
  D and **the entire trajectories at all strictly smaller levels**.
* Put X_i=X_i(0), Y_i=X_i(1), and B_s=X_0(s). Then

      H(B_0 | B_1,B_2,...,D)
        = H(X_0 | Y_i for i≤0, D)
        = H([X_(-1)=0] | Y_i for i<0, D)
        ≥ 1/(2g) ≥ λ/2.                                      (4)

Thus it would suffice to prove that in every such stationary
array, the previous zero test at a marker can be recovered from
the current spatial past and D. Another sufficient condition is
given below. Neither recovery nor subexponential growth has been
proved.

### Construction

Choose a marker uniformly on the finite branch, center it at
level zero, and choose a uniform phase on the final cycle. Keep
the markers in order with the chosen one numbered zero. For any
fixed window of marker indices the chance of hitting either end
tends to zero. Missing gaps can be filled with twos and missing
heights with zeros while taking limits.

For each fixed gap index, its expectation is at most n divided
by the number of markers, plus a term tending to zero. Indeed
the sum over possible centers uses each actual gap at most once.
All fixed finite sets of gaps are therefore tight. Heights are
also tight since a marker is binary and the height increases by
at most one per level. Take a subsequential limit of all finite
distributions. The mean bound follows by first truncating the gap.
Moving the center one marker changes the uniform finite choice only
at the ends, proving invariance. The update, saturation and parity
pass to the limit by their local formulas.

In the finite system, shifting by the period just before the chosen
doubling flips its marker bit and preserves the entire trajectory
at every lower level. This proves fairness and independence for
finite observations, hence in the limit for the full lower
trajectories and D. In particular every finite list of marker bits
at a fixed phase consists of independent fair bits given D.

### Entropy of one marker

The local reconstruction of Section 3 applies also in the limit.
For clarity, to compute one predecessor value b_s from a, the
number of flat steps of a before the first change is at most b_s,
since each such step forces b to fall. Thus even a one-sided
infinite flat tail is excluded at every level. The same window
bound follows with no periodicity assumption.

Given D put R_j=−M_(-j). The 2R_j+2 bits beginning at phase zero
determine the j+1 marker bits from −j through zero there. Condition
on a fixed gap sequence. The temporal process remains stationary
because D does not change under a phase step. Its entropy rate
is therefore at least

    limsup_(j→∞) (j+1)/(2R_j+2).

Indeed the entropy per letter of prefixes converges to the
entropy of the first letter given the infinite future, by the
chain rule read backwards. Average over D. The fractions are
bounded by one, so the expectation of the limsup is at least the
limsup of expectations. Convexity of the reciprocal and
E R_j=jg now give the bound in (4).

The future B_1,B_2,... determines all Y_i for i≤0 by the same
reconstruction. Conversely those Y_i give the whole future by T.
At a marker the bit flips exactly at a zero of the preceding
saturated level. Thus B_0 equals Y_0 XOR [X_(-1)=0]. The fair
bit Y_0 is independent of all lower trajectories and D, giving
both equalities in (4).
