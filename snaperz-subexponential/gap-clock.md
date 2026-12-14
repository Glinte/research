# A local exchange algebra for particle clocks

At fixed width n>=2, write N=n-1. Omit the final gap from the
[rank description](facilitated-sweep.md). The root is 0^N and
the sweep F on the remaining gaps applies H to successive pairs
from left to right, then toggles the last 0 or 1. Here

    H(0,b+1)=(1,b),       H(1,b)=(0,b+1),

with every other pair fixed. Write theta for the final toggle,
including theta(a)=a for a>=2. Indeed the missing gap is always
positive on Catalan inputs. This rule extends the dynamics to a
permutation of **all** N-tuples of nonnegative integers. The
root orbit stays in the Catalan subset, where every sum of the
first i gaps is at most i.

We give an exact local system for deterministic modular clocks.
Each letter a at each position has two possible transitions X_a
and Y_a, called colors. Only the Y transitions are needed to
evaluate the clock. The X transitions certify it by two-site
identities. **Adding X costs no extra states at any cut** once
the all-zero prefix is distinguished. The theorem includes partial
clocks with rejection, noninvertible transitions, and clocks built
just on the true root orbit. We also give the corresponding result
for linear representations of an invariant.

## 1. Count both observables with one kind of defect

Over a finite commutative coefficient ring choose a unit u.
Write |z| for the **sum** of the gaps. A partial function h has an
F-invariant domain containing 0^N. Require

    h(Fz)-h(z) = u^|Fz| - P [Fz=0^N].                          (1)

On summing over the root orbit, P equals the evaluation at u of

    D(t) = sum_(z in root orbit) t^|z|.

At u=1 this is the period. For the other readout take a binary
field of size q>n. The final particle's zero-based position is
|z|, so the coefficient of degree n-1 counts terminal visits.
In this field it is

    epsilon_n = sum_(u nonzero) u^(1-n) D(u).                 (2)

Indeed the exponents after shifting are in [1-n,0]. For any
negative exponent -a in the range, some nonzero field element
has a-th power different from one by the polynomial root bound.
Multiplying the summation index by this element forces that
power sum to vanish. The constant sum is one in characteristic
two. Now use [terminal parity](canonical-membership-counting.md).

This counts the actual terminal statistic despite the absence of
a final gap in the input. It never tests the total sum using a
height register.

## 2. The local identities

At any cut the register stores a ring element e. A live transition
at a sends this to u^(-a) e + f and changes the finite state. A
rejection is permanent. Start at state 1 with register zero and
require a distinct state 1 for the all-zero prefix at each internal
cut. The terminal layer has one live destination. Take h(z) to be
the final register times u^|z| after using only Y. Offsets f and
destinations may vary with the position, state, letter and color.

The identities below are on transitions, read in chronological
order. Equality includes matching rejection. On surviving paths
it includes the final state and register for every incoming e.

* At the first position X_a=Y_a.
* At every consecutive pair,

      X_a Y_b = Y_c X_d,               (c,d)=H(a,b).          (3)

* At the last position, for each incoming state s and b=theta(a),
  X_a and Y_b agree on survival. When live their offsets satisfy

      f(Y_b) - u^(a-b) f(X_a) = 1 - P [s=1 and b=0].        (4)

  The Y_0 edge from state 1 must survive.

The [verifier](gap_clock.py) allows a different alphabet at each
layer. A zero period rejects all letters beyond the last stored
column. A positive period repeats that many final columns, starting
at a letter at least two. Require a multiple of the order of u
so that the scaling also repeats. In (3) the second letter must
be tested **one beyond** the last stored column since the exchange
can lower that letter. This checks the transition back to the start
of a repeating block in both directions. Larger second letters
give the same tests by translation or reject on both sides. A
first letter at least two is inert and needs just its own column.

**Soundness.** Color the first letter X. Move it through the word
using (3). The register and acceptance are unchanged. Apply (4),
which finishes exactly the sweep F. The incoming register terms
cancel since u^(a-b) u^(-a)=u^(-b). Multiplying by u^|Fz| gives
(1), with the exceptional multiplier equal to one at the root.

## 3. Why the extra transitions are free

Given a partial h satisfying (1), normalize h(0^N)=0 by translation.
For a prefix p consider the partial function of suffix z

    R_p(z) = u^(-|p|) h(pz).

Discard empty domains. Merge two prefixes when their functions
agree up to a constant on identical domains, keeping the all-zero
prefix separate at internal cuts. The resulting classes are the
least possible live states for deterministic Y evaluation with
this register and flag. Indeed two prefixes reaching the same
state can only differ by the register offset in R_p. Conversely
choose one function R_s per class and constants e_p with
R_p=e_p+R_s. The initial function is h and at the final cut use
the zero function on the empty suffix. Factoring

    R_s(az) = f(Y_a) + u^a R_t(z)

gives a well-defined transition to the class t of pa with offset
e_(pa)-u^(-a)e_p. The flag after a depends only on the previous
flag and a. Reject when the left side has empty domain.

For X_a take the prefix pa and run the pair gates in **reverse**
order on that prefix, omitting the end toggle. Call the result v.
The full sweep satisfies

    F(vz) = p F'(az),

where F' uses the suffix only, including its end toggle. The
prefix gates simply undo the reverse order. Thus by (1)

    R_v(z) = e_p + u^(-a) (
        R_s(F'(az)) - u^|F'(az)| + P [p all zero and F'(az) all zero]
    ).                                                       (5)

Both sides are defined simultaneously. The bracket term depends
only on s,a and z. The flag of v is again determined by the old
flag and a, by conservation of gap sum. Therefore taking the state
of v and offset e_v-u^(-a)e_p gives a well-defined X_a, rejecting
if v has no live continuation. No new states were needed.

To see (3), a first X on pa followed by Y_b gives the prefix
obtained by reversing the gates on pa and then appending b.
After Y_c X_d the first reversed gate replaces c,d by a,b,
and the result is the same. Intermediate dead prefixes cannot
produce live final prefixes, by (5) for X and by restriction for
Y. All live offsets telescope to e_final-u^(-a-b)e_p. The
one-letter reverse scan is empty, proving the left boundary.
At the last site (5) gives exactly (4). This proves completeness,
including for an h supported just on the root orbit. In that case
one may take the letter bound at position i to be i. The reverse
prefix gates preserve all Catalan prefix inequalities in both
directions.

## 4. Invariant functions and linear ranks

For any field-valued invariant g on all gap words the corresponding
linear system has X=Y on the left, (3) in the interior, and
X_a=Y_theta(a) at the right boundary. The register and additive
costs are absent. At each cut form the matrix g(pz) with prefixes
as rows. Even for a countable alphabet, the span of its rows is
a representation space of precisely the necessary dimension.

In fact on a row r(z) the two transitions are the linear maps
to functions of one fewer letter

    Y_a r = (z -> r(az)),       X_a r = (z -> r(F'(az))).

Both land in the next row space, by the reverse prefix identity
above and invariance. Equation (3) and both boundaries follow
as before. Any linear representation already factors the prefix
matrix through its state space just by using Y, proving equality
of the minimum dimensions. For a Catalan invariant extended by
zero, one can also grade the spaces by prefix gap sum, interpreting
rows outside their compatible suffix set by zero. The same proof
applies since the reverse prefix scan preserves that sum.

## 5. Checks and scope

Run `python -m unittest test_gap_clock`. Tests compare the free
end rule with all Catalan inputs through width nine, verify (1)
directly on boxes of inputs including foreign words, and recover
the exact period residues and terminal parity through width 14.
The `lap_clock` control constructs the least deterministic widths
for the clock whose domain is exactly the known root orbit. It
does pay for that orbit. The local equations permit larger domains
and do not need that construction for verification. A small-width
existence theorem for the counting problem remains open.
