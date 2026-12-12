# Independent binary blocks and finite times of protection

Use the [circular sweep G](cyclic-fuss.md) on labelled ranks.
Write B(m) for the binary word consisting of a zero followed by
m-1 ones. The qualifying lengths are

    k=1      m >= 4
    k=2      m >= 3.

**Theorem.** A circular concatenation of qualifying blocks, in any
order and at any rotation, returns to exactly its starting state at
its first positive binary return. Its period is the lcm of the
individual block periods q(k,m). The same local periods give
divisibility constraints for a word that contains some shorter blocks.

The [algorithm](cyclic_blocks.py) takes exp(O(M)) poly(n) bit work to
obtain the period and a table for signed jumps when the largest block
has M ranks and the circle has n. Thus the bound is subexponential for
M=o(n). For instance, take one block of each length 3 through 20 at
k=2. This gives 207 ranks. Just 25,645 single-block states suffice for
the exact period

    144705092810912156201975990400.

Neither a bound on q(k,m) subexponential in m nor such a decomposition
of the canonical packed orbit follows. In fact these blocks belong to
silent sectors of the finite sweep.

## 1. Isolation

Cut just before B(m) and use first the finite [position sweep](fuss-sweep.md)
with positions w_i=ki-x_i, starting at x=B(m). The claims we need are

* x_0=0, and x_i>=1 for every i>=2 at every time,
* the only binary state on this finite orbit is B(m).

To see this, put k particles at each w_i and write D for this occupancy
word of size N=km. Let R be the ordinary decreasing gate scan, A the
ordinary increasing scan and S the [suffix triangle](reflection-bridge.md)
fixing the head. We have S R = A S and R^k on D realizes the finite
position sweep by [duplication](orbit-lift-diagonal.md). For zero-based
site j, the prefix mass through j in S D equals that through j in
R^j D. Indeed the execution of S can be ordered as decreasing passes
on gate indices >=1, >=2, and so on. This reorders disjoint gates only.
Omitting the gates strictly below i on pass i does not change the
inputs at gates >=i on that pass. All subsequent passes after j
preserve the prefix mass through j.

At the proposed initial state this gives

    k=1    S D = (2, N-2, 0,...,0)
    k=2    S D = (2, 1, N-3, 0,...,0).

For k=1 the first decreasing scan collects all particles in sites 0,1.
For k=2 the first scan has mass three through site 1. Two scans give
the positions 0,2,2,...,2, each repeated twice. Thus the first case
has invariant chi=1, and the second is in the staggered sector with
eta=1. See the [color formulas and floors](color-floor-profiles.md).
For k=1, chi=1 implies the first two cells have sum at least three,
including on odd widths. For k=2, eta=1 gives mass at least four in
the first three cells.

Consequently, in every ordinary phase of S D the height at cut k+1
is at least one. The same holds for all cuts from there through N-1.
It holds initially, and any gate decreasing a cut height leaves it
at least the newly finalized height one cut earlier. All subsequent
gates preserve that cut. The prefix identity and S R = A S now give
the same strict positivity in every R phase of D, since R is a
permutation. At cut ki for i>=2 the particle of zero-based rank ki
must therefore occur strictly before site ki. This proves x_i>=1.

The only other possible binary state starts 0,0,1 and has ones
thereafter. Its S image starts with 1,1 at k=1, and 2,0,2,0 at
k=2, contradicting the respective invariant. Indeed in the first
case the mass through site 1 after one decreasing scan is two.
In the second the masses through sites 1,2,3 after respectively
one, two and three decreasing scans are 2,4,4. The two-scan positions
begin 0,0,4 in pair units. This proves both claims.

In particular q(k,m) equals the period under A of the displayed S D
divided by k. At k=2 this uses the alternation of disjoint sectors.
The finite orbit obeys the circular rule throughout, since its last
depth is positive, its first is zero, and this zero never triggers
the last copy test. Exactly the same argument works at every seam
between blocks, even when they start at different phases. For the
simultaneously binary start, binary times on block m are precisely
the multiples of q(k,m). This proves the lcm assertion. The
[profile count](cyclic-fuss.md) bounds q by binom((k+1)m-1,m-1).
After tabulation, a signed jump needs only reductions modulo the
individual periods and copying out one row per block.

## 2. How quickly can a short block affect the later ones?

Take an arbitrary nonconstant binary start. Split it at its zeros
into words B(m), now admitting short lengths. Consider a consecutive
run of qualifying blocks following a short one. Set u=1 for its
first block. For each block in turn take z to be the state of this
block in isolation at time u. Assign the next block the time

    u' = u + m + max_(1<=j<m) (z_j-j).                       (1)

**Claim.** For the current block every binary return time t<=u is a
multiple of q(k,m). Thus the actual first binary return satisfies all
these conditions at once. They apply also to the complemented input,
which gives the same state after one step.

For the proof use the stronger property that all ranks of the block
and the following zero agree with isolation strictly before u. At u
the following zero still agrees, and every rank of the block is at
least the corresponding z_j. In fact only its initial zero can be
disturbed from the left on this last step. If disturbed it increases,
and its effect downstream on this step is only via copies. This
proves the property at the first block and explains why it implies
the binary-return condition even at time u.

A depth can decrease by at most one per tick. Further, a new zero
can appear at a positive site only from depth one with a zero
immediately to its left. Since z_j>0 for j>=2, the first zero on the
last rank at or after u must have passed every rank j=1,...,m-1
at a time at least u+z_j, with at least m-1-j further ticks to reach
the last rank. Hence the following zero stays unchanged through
time u'-1. The next block evolves in isolation up to that time.
Its right boundary stays zero by the positivity of its own last
rank. The step at u' gives the stronger property again, completing
induction. If the word exits earlier, all claims are restricted to
times through the exit. In particular (1) gives at least m-1
additional ticks of protection per block.

The function `guards` caps the times at any chosen positive horizon H,
default 2n. It tabulates each isolated path only until its return
or H. A missing period excludes every positive time through the
assigned bound. A constant run of length r in either bit also forces
t>=k(r-1), since its last depth just after the first step is k(r-1).
The function `lower_bound` intersects these tests by taking an lcm
on each interval between consecutive deadlines. With the default H
this takes polynomial time for **every** binary input. On a circle
with no short blocks one can use H for every deadline or use the
full product algorithm.

## Checks

Run `python3 -m unittest test_cyclic_blocks`. The [tests](test_cyclic_blocks.py)
compare the finite, ordinary and circular periods, check a mixed
product at several origins, and test a 5000-bit signed jump. They
also check every constraint on all nonconstant binary words through
nine ranks at both thresholds.
