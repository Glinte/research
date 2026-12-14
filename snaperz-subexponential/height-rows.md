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

[Section 11](#11-saving-two-paired-bits-per-gap) saves two
paired bits per intervening gap. In the stationary law
[Section 13](#13-recovering-older-phases-through-several-markers)
also recovers earlier phases at an average of one phase per
marker. Together these improve the entropy bound in (4) to
1/(2g−5). The [crossing argument](#14-overtaking-zeros)
saves a number of phases growing logarithmically in each
marker gap. Combining it with the [two-pair test](#15-two-earlier-pairs)
gives at least 1/(2g−7) when all gaps are at least 62. The
[rank comparison](#16-comparing-the-first-different-rank) saves
at least 1+ceil(log₂(d/2)) paired bits deterministically at each
gap d. The [first decrease test](#17-first-times-that-the-high-ranks-fall-to-one)
then yields at least 1/(2g−18) for gaps of at least 106.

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

## 6. A reset test for the predecessor entropy

In the stationary law of Section 5 put

    x_i=1+X_(i−1)−X_i,      y_i=1+Y_(i−1)−Y_i,
    u_i=1+Y_i−X_i.

Read y from right to left. The update T implies

    u_(i−1) = y_i       if u_i=0,
              0         if u_i=1,
              y_i+1     if u_i≥2.                             (5)

Indeed y_i=x_i+u_(i−1)−u_i. In the three cases x_i is zero,
u_(i−1) is zero, or x_i=u_i−1, respectively. A zero in y sends
all three classes of u into {0,1}. A one exchanges those two
classes. Therefore the pattern 0, any number of ones, 0 resets
the carry to zero, regardless of what lay farther right.

Let N_r be the absence of that pattern in y_(-r+1),...,y_0.
A quantitative consequence is

    1/(2g) ≤ Pr(N_r) + sum_(i=−r+1)^0 L_i,
    L_i = H(X_i | X_j for j<i, Y_i, D).                       (6)

Indeed Y through level zero and the single bit X_0 recover all X
through zero by (5). Off N_r, Y alone through zero recovers X
through −r. Thus the residual entropy through −r is at most Pr(N_r).
Use the chain rule on the remaining r sites and discard some of
the conditioning to bound the rest by the sum in (6). Equation
(4) supplies the lower bound.

In (6) the loss L_i is zero at each marked site and the saturated
site immediately before it, conditional on D specifying these
roles. At a marker the lower neighbor tells whether to flip. At a
saturated site, either X_i=0 or X_i=X_(i−1)+1. The two give
different Y_i by T. At an arbitrary site
with b=X_(i−1) there are two possible sources of positive loss.

* If the lower neighbor falls, X_i=b and X_i=b+1 both give Y_i=b.
* Otherwise, all X_i≤b give Y_i=b+1.

Finite periodic rows are conditionally injective with the entire
prefix and branch known, by invertibility on their cycle. This
does not establish L_i=0 in a limit. The prefix needed to make a
site predictable can grow faster than any fixed window.

### What can prevent a reset

Put E equal to the intersection of all N_r. On E almost surely
the entire spatial row Y is shallow, meaning it takes only the
values zero and one. In fact there are bits z_j such that

    X_(2j)=z_j,       X_(2j+1)=2z_j,
    Y_(2j)=1 XOR z_j XOR z_(j−1),       Y_(2j+1)=1.           (7)

To prove this, the event of no reset to the left of a marker
decreases as the marker moves right. Its probability is unchanged
by recentering. Thus E agrees almost surely at all markers, giving
no reset anywhere on the line. In a block of n successive marker
gaps, sum y_i−1 from just after the first marker through the last.
The answer is between −1 and 1 since both endpoint heights are
bits. Delete ones and call each remaining y_i≥2 high. There cannot
be two adjacent zeros in the reduced list. Thus the number of
zeros is at most the high count plus one. The total excess of
highs over two is at most two, and there are at most two pairs of
consecutive highs in the reduced list. Since n is arbitrary,
invariance under recentering on E excludes both defects. Indeed
the expected defect count in n disjoint translates of any fixed
finite block would otherwise grow linearly.

The remaining zeros and twos alternate, so the range of Y has
diameter at most one. Since infinitely many fair independent
marker bits take both values almost surely, Y is shallow. If the
odd levels were zero, a one at an even level would keep the next
odd level at zero after T, violating parity. Thus all odd levels
of Y are one, and those of X have even values at most two. The
even levels of X cannot be two, since that would produce three
at the next odd level of Y. Writing the even levels as z_j, T
gives X_(2j+1)=2z_j and then the stated formula for Y_(2j).

Consequently positive exponential growth requires either a
positive loss at some finite distance to the left of a marker,
or positive probability for (7). The estimate does not by itself
exclude either possibility.

## 7. Common phase information carries zero entropy

A binary observation of the stationary array, invariant almost
surely under recentering at the next marker, has temporal entropy
rate zero. In particular let E_s be the indicator that the spatial
row X(s) has no reset anywhere, as in Section 6. The whole sequence
of E_s may be added to the conditioning in (4) without changing
the entropy bound.

Here is a direct proof. At a fixed phase group the spatial row
into blocks between consecutive markers, including the first
marker of each block. This gives a stationary process W_j under
marker shifts, of finite one-letter entropy. The block length has
finite mean, hence finite entropy by comparison with a geometric
distribution. Given length d there are at most exponentially many
blocks in d. Indeed the starting height is a bit and the d
nonnegative occupancies through the next marker sum to at most
d+1, giving at most twice binom(2d+1,d) choices.

The full array need not follow from the row at time zero. First
approximate the invariant observation to error probability δ by
a function of finitely many blocks on finitely many phases, and
translate this approximation in time and marker index. Such an
approximation exists since finite observations generate the array
and D. If the earliest needed phase is −a with a≥0, use W for
the row there. The first t letters of the observed process can
now be predicted, with error probability at most δ per letter,
from O(t) consecutive W blocks. The forward rule uses only two
earlier levels per tick. The block lengths already record the
marked locations needed for the approximation.

By invariance the same prediction can be made from either of
two disjoint adjacent windows U,V of that length. Their mutual
information is o(t) by the spatial entropy rate, since it is
twice the entropy of one window minus that of a double window.
For the observed t-letter word Z,

    H(Z) ≤ I(U,V) + H(Z | U) + H(Z | V)
         ≤ o(t) + 2t H_binary(δ),

where I(U,V) denotes mutual information and δ<1/2. For the first
inequality use I(U,V)≥I(Z,V)−H(Z | U). For the second, given
a window it is enough to specify the prediction error bits.
Letting δ decrease to zero proves the assertion.

In particular, in computing the conditional entropy rate of B,
one can supply the E sequence for free. For fixed r, first encode
E from −r through t+r, costing o(t) bits of entropy. Then use
the conditional entropy chain rule on B from t−1 down to zero,
keeping D and conditioning at each step on up to r future B bits
and the 2r+1 nearby E bits. Divide by t, let t increase without
bound, and then let r increase. The result is

    H(B_0 | B_1,B_2,..., D, all E_s) = H(B_0 | B_1,B_2,..., D).

Each E_s is measurable from the entire lower trajectories at any
marker. In fact no reset anywhere agrees almost surely with no
reset to the left of that marker by Section 6. Therefore conditioning
on all E_s preserves the independence of the marker bit from all
lower trajectories. The proof of (4) now applies unchanged.

## 8. Testing simultaneous rows with no reset

Two phases with E_s=1 can be separated by a positive distance
less than 30 only at distance six. In that case the seven heights
at every level immediately before a marker are exactly

    1, 0, 3, 2, 1, 0, 1.

Consequently the right side of (6) can be replaced by

    1/30 + Pr(N_r and not E_1) + sum_(i=−r+1)^0 L_i.           (8)

Indeed the switch at phase zero is forced when E_(−5)=E_1=1.
Phase indices s with E_s=1 and E_(s−6)=0 have mutual spacing at
least 30, so their probability is at most 1/30. Condition on the
E sequence using Section 7. Off N_r the reset still works, and
the local conditional losses can only decrease.

### Transfer for a specified distance T

Consider phases 0 and T with E_0=E_T=1. By (7) the distance T
is even. At both ends every odd level has height one and each
even level is binary. Take as a vertex an odd level's T+1 heights
a on this interval. At a marker immediately after this level,
a is saturated. All such starting vertices come from compositions
of T/2. Start with one, and for each part r append zero followed
by 2r−1, 2r−2, ..., 1. Indeed a positive entry must fall and every
jump from zero reaches an odd value by phase parity.

Take two more levels b,c with initial values e,1 for e=0 or 1.
The update (2) determines both on the entire phase interval.
Keep the edge labelled e to c if b_T≤1 and c_T=1. Construct
only vertices reachable from the saturated starts. The graph is
finite since a_s≤1+T−s by the one-step bound on falling.

If the endpoint event has positive probability then some saturated
vertex has **both outgoing edges inside its own strongly connected
component**. More precisely this applies to any saturated vertex
seen immediately before a marker with positive probability on
the event. The marker bit is independent of the lower history
and of the event itself by Section 7, so both edges occur. Almost
surely that vertex recurs before a later marker by stationarity
under recentering. For example, the events that a specified
marker gives the last such occurrence are disjoint and have
equal probability, hence each has probability zero. The segment
up to a recurrence supplies the directed return.

The [finite calculation](carry_return_resets.py) tests all even
T from 2 through 28. Only T=6 has a surviving saturated vertex,
the one displayed above. This proves (8). Run
`python3 -m unittest -q carry_return_resets_test` for the
[checks](carry_return_resets_test.py) of the list of saturations,
the two transfers and the component test. Larger return distances
remain open.

## 9. A marker resolves the inverse with probability at least one half

The common failure in Section 6 can be **eliminated entirely** as
a source of entropy. The following finite test also works on an
individual finite branch at a uniform phase.

**Lemma.** Compare two histories with a marker at level i. Assume
they agree in Y on the 22 sites from i through i+21, and have
different values of X_i. In both histories,

    X_i(−4)=0.                                               (9)

Here time zero is the old row X and time one the common observation
of Y. The histories must extend back through time −13. No condition
on the sites beyond i+21 is needed.

### From one ambiguous marker to eleven pairs

At a marker the bit can change only from an even phase to an
odd phase, by Section 4. In comparing histories the parity is
fixed by Y_(i+1). Thus X has even values at odd levels and Y has
odd values there. In fact throughout the 22 sites the two X
restrictions have the form

    P(z) = (z_0,2z_0,z_1,2z_1,...,z_10,2z_10)

and P of its bitwise complement.

For the induction, at an even level j suppose Y_j is a bit and
the two X_j are the two bits. Then Y_(j+1)=1, and u_(j+1) is
either zero or two. Since y_(j+1)=Y_j, equation (5) forces
X_(j+1)=2X_j. In particular u_(j+1) takes both zero and two.
If j+2 is included, y_(j+2)=2−Y_(j+2) cannot be zero since
(5) must produce two. Hence Y_(j+2) is binary, and (5) again
forces X_(j+2) to take the two distinct bits. This proves the
claimed form.

### A finite backward calculation

Given any known row v of length d starting at the marker, try
each of the three classes 0,1,≥2 for the rightmost carry in (5).
Compute the preceding row on its first d−1 sites, discarding the
last site. Reject negative heights, incorrect parity at odd
levels and a first entry above one. Every actual predecessor
is retained, since (5) uses only the class of the entering carry.

Start at P(z), take thirteen such backward steps, and record the
set of possible first entries at step four among surviving paths.
The [calculation](carry_return_resets.py) tries this also on P of
the complement. Of the 1024 words z beginning with zero just
twelve have both sets nonempty. They are

    00101100000   00101100001   00101100100   00101100101
    00101100110   00101100111   00101111000   00101111001
    00101111010   00101111011   00101111110   00101111111

For every one, both recorded sets are {0}, proving (9). The
[tests](carry_return_resets_test.py) check the certificate and
inclusion of actual predecessors.

### Consequences

Suppose a cut is followed, including the cut itself, by r markers
with their 22-site windows available. Observe Y from the cut to
the end of the last window. Condition also on the marked positions.
If two compatible old rows disagree at the cut, they must disagree
at **every** intervening site. Agreement at one site would give
the same carry there and, by (5), the same row back to the cut.
By (9) all r marker bits four phases earlier must therefore be
zero. These bits are independent and fair, so the probability of
ambiguity is at most 2^(−r). In particular the entire new row
determines the old row almost surely given D.

On E the same conclusion at the marker needs only the new
**past**. To see it, on E write F_j for the information in D
and Y through marker M_j. The event E itself is measurable there.
By (7), given F_j for j≥0, the old bits at markers zero and M_j
determine each other by XOR with known Y entries. Therefore

    H(X_0 | F_j, E) = H(X_(M_j) | F_j, E) = H(X_0 | F_0, E),

where the entropies here are under the law conditioned on the
event E if it has positive probability. The last equality is
stationarity under recentering. As j increases the left side tends
to zero by the inverse determination just proved. Thus E contributes
no entropy to (4).

In (6) one may consequently replace Pr(N_r) by Pr(N_r and not E).
The latter tends to zero. Exponential growth would require positive
conditional loss L_i at some finite distance from a marker. What
remains is a question about the hidden heights between marked
levels, even though the inverse from the full spatial row is
almost surely unique.

### At least half the entropy must be regenerated

There is a quantitative version requiring no conditioning on E.
Write α=H(X_0 | F_0) for (4). The
[doubling gap bound](clock-lift-doublings.md) gives M_1≥34
almost surely. Its finitely many initial exceptions disappear
when centering at a uniform marker. Thus F_1 includes the whole
22-site test at level zero.

Put U=[X_(−1)=0] and S={X_0(−4)=0}. The bit U and X_0 determine
each other given F_1, since Y_0 is present. At every observation
of F_1 with nontrivial posterior for U, both old marker values
are possible and (9) forces S. Hence

    H(X_0 | F_1) = H(U | F_1)
                 = Pr(S) H(U | F_1, S occurs)
                 ≤ Pr(S) H(U | Y_i for i<0, D, S occurs)
                 = α/2.                                      (10)

The second equality holds because outside the ambiguous
observations the bit is already determined. The last uses
independence of S from D and all lower trajectories.

By (5) the whole X past through a specified marker has the same
residual entropy as its last entry when the corresponding Y past
is known. At M_1 this is α by stationarity. Subtract (10) to get

    H(X_1,...,X_(M_1) | X_i for i≤0, F_1) ≥ α/2 ≥ 1/(4g).     (11)

The random endpoint is specified by D. Consequently the sum of
the local losses in (6) over one marker interval, computed given
the gaps and then averaged, is at least 1/(4g). This follows by
the chain rule in (11), dropping all Y observations except the
current one at each site.

## 10. Mixing of the marker choices given all observations of zero phase entropy

Continue with the law in Section 5. Let σ advance the phase and τ
recenter at the next marker. These shifts commute. For a finite
observation Z write h_σ(Z | D) for the phase entropy rate given
the entire gap sequence, and likewise h_τ for the marker rate.
Let P contain D and all binary observations on the array with
h_σ(Z | D)=0. This is the relative Pinsker factor for σ. In
particular it contains every phase-invariant event and every
event invariant under **any fixed positive power** of σ.

**Theorem.** For every binary observation Z in P,

    h_τ(Z | D) = 0.

Consequently each marker bit at a fixed phase stays fair given
P **and** all trajectories at strictly smaller levels. In
particular its whole column still has the same conditional law
as its complement. For instance the phase averages of the two bits
are both one half even along every fixed arithmetic progression.

There is a stronger independence statement at distant phases.
Let U consist of the k bits at phase zero at any k specified
markers of index at most zero. Then

    H(U | P, X_i(s) for i≤0 and s≥r) → k     as r→∞.          (12)

In particular m samples of U at arbitrary increasing phases of
successive spacings at least r have joint entropy at least
m(k−δ_r) given P, with δ_r tending to zero independently of m.
At fixed m the joint conditional law approaches uniform in
mean total variation. This applies to every rapid-growth limit
of Section 5. It does not assert mixing on a single finite cycle.

### One upper marker suffices for the entropy comparison

For either shift the observations of zero rate given D are
closed under finite tuples by subadditivity. They are also
closed under measurable binary functions of any collection of
such observations and D. Indeed approximate the function by one
depending on finitely many observations and D to error δ<1/2.
This adds at most H_binary(δ) to the rate by coding the errors.
Both shifts preserve P by commutation and invariance of the
information in D.

The phase entropy rate h of B is unchanged when P is supplied.
Here and below the rate h is conditional on D. To verify the
claim for any finite list from P, encode all their phase
translates through n phases, with a fixed number of extra phases
on both sides. The cost given D is o(n). Use the conditional
chain rule on the n bits of B in reverse, retaining a fixed
future of B and a fixed window of the extra observations at
each interior bit. Divide by n and let n increase, then increase
the windows. Approximating conditional probabilities by finite
lists proves

    H(B_0 | B_1,B_2,..., P) = h,
    I((B_0,...,B_(n−1)) ; P | D) = o(n).                     (13)

For the second line the conditional block entropy with P
is at least nh by the first line and phase stationarity.

Take Z in P and approximate it to error δ by the gaps and
a fixed finite set of array coordinates. The observation can
first be shifted down by a fixed number of markers so that the
approximating coordinates are all at or below marker zero.
This shift does not change the rate. We can bound their depths
below this marker by a fixed integer b, and their phases by
an interval [−b,b], at the expense of another error δ. Indeed
each of the finitely many gaps involved is almost surely finite.

Now approximate the translates at markers 0 through −k+1.
On the event −M_(−k)≤Ck, every required coordinate lies
within Ck+b levels below marker zero. Its height is at most
Ck+b+1. By Section 3 an interval of O_C(k+b) consecutive
bits of B therefore suffices for all of them. The gap sequence
is supplied, and the exceptional event has probability at most
g/C by Markov's inequality. Choose C large enough to make this
at most δ.

The k observations lie in P, so their mutual information with
this block given D is o(k) by (13). Their remaining entropy
given the block and D is at most k H_binary(3δ) by the
approximations, for 3δ<1/2. Letting δ decrease proves the
zero marker rate.

### Keeping the lower histories in the conditioning

Let L_j denote D and the whole trajectories strictly below
marker j. Write U_j for its bit at phase zero. For any finite
list Z from P supply its translates through markers 0,...,n−1.
By Section 5 the n bits U_0,...,U_(n−1) have entropy n given
L_0. Supplying the list costs o(n) given D. To keep the
conditioning on the intermediate levels, apply the chain rule
to **information about the list** along the increasing
sequence L_j. For 0≤j<n, the bit U_j belongs to L_(j+1).
Thus with V the supplied list and its translates,

    o(n) = H(V | D)
         ≥ sum_(j=0)^(n−1) I(U_j ; V | L_j)
         ≥ n I(U_0 ; Z | L_0).

The last line uses marker stationarity. This proves fairness
even after giving P by finite approximation. The flip rule at
a marker determines its entire column from that bit and the
lower trajectories, proving complement symmetry. The phase
average claim follows by the ergodic theorem for the relevant
power of σ, whose invariant events belong to P.

### Remote future and widely spaced samples

By Section 5, P and B from phase r onward give exactly the
conditioning in (12). Put F_r equal to this information and
let F be the intersection over r. Every binary observation Z
in F has zero phase rate given D. Indeed supplying F does not
lower the conditional entropy of B_0 given its future and D,
since F is contained in F_1 and (13) applies.
As in (13), F therefore contains only o(n) bits of information
about any n consecutive bits of B given D. Approximate Z using
a finite list from P, D and a finite window of B to error δ.
Its n translates belong to F and are approximated from n+O(1)
bits of B together with the translates of that finite list.
The latter cost o(n) bits given D, proving the claim by the
same error bound. Thus F equals P up to null events.

The k bits in U are independent and fair given P by exposing
them in order of increasing marker. Conditional probabilities
of their patterns given F_r converge in mean to those given F.
For example these conditional expectations are L² projections
onto decreasing closed subspaces. Their squared norms decrease,
the squared distances equal differences of squared norms and
the limit is the projection onto the intersection. Continuity
of finite-alphabet entropy now gives (12). It even allows an
additional **fixed finite** observation from below the lowest
specified marker in the conditioning. Apply the same convergence
to the joint patterns and subtract the entropy of that observation.
For the sampling claim apply the chain rule
in reverse to samples spaced by at least r. All later samples
are available in the corresponding F_r, proving the joint
entropy bound. For fixed m, uniform is the unique maximizer
of entropy on the compact probability simplex, giving the
total variation assertion.

## 11. Saving two paired bits per gap

Take any two positive saturated levels, D levels apart. Use
the phase convention in Section 4. In the binary column just
after the earlier saturation write y_i for the bit at phases
2i+1 and 2i+2. Write z for the analogous column after the later
saturation. There may be any number of intermediate saturations.

**Theorem.** The following window suffices to determine y_i.

    z_i, z_(i+1), ..., z_(i+D−2).

Thus k+1 such bits at the same phase across successive distances
D_1,...,D_k use a single window of length 1+sum_j(D_j−2)
in the top paired column. In the stationary law this improves
the lower bound on h in (4) to

    h ≥ 1/(2(g−2)).

### Following the rightmost possible dependence

Write C for the column immediately above the lower binary one.
At s=2i+2 we have C_s=2y_i, and at every odd phase C is one
by the lift formula. In particular D cannot be two, since
saturation of C would require an identically zero y. Thus
L=D−2 is at least two. Write S for the upper saturation, so
C is obtained by L predecessor steps from S.

It suffices to prove that if C_s=0, the entire computation of
this zero finishes within the supplied window. Indeed an
unfinished computation will then certify y_i=1.

For computing b_j from a one level above, draw a dependency
to every inspected a_u as in Section 3. Its index plus height
is at most j+b_j+2. Equality is possible only at the very
last inspection and only on a strict rise. More explicitly
the scanned entries have the form

    a_j = ... = a_(u−1) = v,      a_u > v.

On such a step to equality, if b_j is itself a strict rise
from b_(j−1), then

    b_(j−1) = a_j − [a_j>a_(j−1)] ≤ v = a_(u−1).

Indeed a flat step from a_(j−1) to a_j would force b to drop
there. Thus the heights just **before** the successive rises
on a path of equalities cannot decrease.

Suppose a dependency path from the specified zero to S attains
equality at every step. The first step must inspect 0 then 1
at s and s+1, since b_s=0 in the formula of Section 3. The last
rise in S must be from zero by saturation. Hence the second
step must also rise from zero. Call the column reached there c.
Its inspection starts at s+1, so c_(s+1)=0. Its predecessor
has value zero at s by the first inspection. In (1) this
requires c_s=1, impossible since s is even and c is at an
odd level. This argument also applies at L=2.

Consequently every required entry S_j has j+S_j<s+2L. Both
sides are even, giving j+S_j≤s+2L−2. When using the upper binary
column to compute S_j the first change ends at j+S_j+1,
since either direction of a binary change contributes zero
in the formula of Section 3. No phase beyond s+2L−1 is needed.
This is exactly the first phase of the last available pair.

### Consequences

The [implementation](mass_kernel_markers.py) doubles z on a
given interval, discards the first and last bits and takes
D−1 ordinary truncated predecessor steps. From the first
position on read alternate heights as twice the desired bits.
Fill unfinished entries at the right with ones in the **bit**
output. Composing the resulting windows proves the multiple-gap
claim. The [tests](mass_kernel_markers_test.py) check paired
columns of period through eight in the first forty predecessor
steps and positive saturation levels through level 470 on two
singleton branches.

For the entropy bound, condition on D in the notation of
Section 5, and use the parity bit to start at an odd phase.
This bit has zero phase entropy and can be supplied by Section
10. The k+1 marker bits to recover are independent and fair.
The entropy rate of the paired sequence is twice that of the
original binary sequence at these gaps. Indeed a block of
2n binary entries is given by n paired entries up to the
parity bit and one endpoint, and the two parity classes differ
by a shift. Apply the argument of Section 5 with window length
1+R_k−2k and mean gap g−2 in the paired sequence. Dividing by
two gives the stated bound.

## 12. Detecting the independent choices from the height law

The limiting law of Section 5 initially comes with distinguished
doublings. There is also a description using **only heights**.
Pass to a law stationary under individual level shifts ρ. For
any observation f take its expectation to be

    (1/g) E sum_(j=0)^(D_0−1) f(ρ^j X).

Here ρ places the next level at the origin and D_0=M_1−M_0.
Stationarity follows by telescoping and recentering at M_1.
Forget the marked subset. Write L_i for all trajectories at
levels strictly below i.

**Theorem.** Under this law every saturation has one of two
kinds of binary lift, distinguished by L_i.

* The bit at level i and phase zero is either determined by L_i
  or conditionally fair. No other conditional probability occurs.
* In the deterministic case the bit can be read even from the
  single row at phase zero on levels strictly below i, with
  almost sure determination allowing the whole infinite row.
* The levels with a fair choice include all the originally
  distinguished doublings almost surely. They have density in
  expectation at least 1/g. Their indicator sequence, and the
  indicator sequence of **all** saturations, have zero entropy
  rate along the levels.

Given the strictly lower trajectories there is no choice at
unsaturated lifts. For any interval of k levels, the conditional
entropy of all k complete trajectories given those below the
interval is therefore k times the probability of a fair choice.
The same holds if one also supplies every observation of zero
phase entropy. The unknown information at unsaturated lifts
given just a single earlier row, as in Section 9, can still be
positive.

### The two zero-entropy factors agree

For binary observations Z of the unmarked array,

    h_σ(Z)=0    if and only if    h_ρ(Z)=0.                    (14)

Here both rates are absolute. No gap sequence is supplied.
Let P_σ and P_ρ be the corresponding factors. As in (13), a
block of n consecutive letters of a finite-entropy process has
only o(n) bits of information about the zero-entropy factor
for the same shift. The argument there also covers countable
alphabets of finite entropy. One can first truncate to finitely
many letters and bound the cost of the missing refinements by n
times the one-letter conditional entropy, which tends to zero
per letter.

Apply this to the two processes

    1+X_i(0)−X_(i+1)(0)      along levels i,
    1+X_0(s+1)−X_0(s)        along phases s.

Each has nonnegative integer letters with mean one and hence
finite entropy by comparison with the geometric law. For the
mean, first clip both heights at the same finite ceiling. Their
difference has mean zero by stationarity. Its negative part
is bounded by one and both parts increase to their limits,
proving the claim even without assuming finite mean height.
To recover an interval of heights from its differences it
suffices to supply one endpoint, which can be clipped at a
fixed cost for an arbitrarily small probability of error.

To see P_σ contained in P_ρ, approximate a binary observation
from P_σ to error δ by finitely many coordinates. Its first k
downward level translates can be approximated from O(k) phases
of one upper column, as in Section 10. Indeed ignore heights
above a fixed cutoff in the requested coordinates at cost at
most another δ per translate, and use the Section 3 formula
through k+O(1) levels. The interval of phases can be chosen
deterministically. Supply the clipped endpoint together with
the differences at cost of another δ in error. Since the k
observations all belong to P_σ, their entropy is bounded by
o(k)+O(1)+k H_binary(3δ). This proves the inclusion.

Conversely approximate the first k phase translates of a
binary observation from P_ρ using one spatial row at the
earliest required phase. Rule T uses only O(k) sites of that
row. The spatial differences and clipped endpoint now suffice
by the same argument. This proves (14).

### A biased choice would have to be deterministic

Let S_i denote saturation immediately below level i. On S_i
write p_i for the probability of X_i(0)=1 given L_i. A phase
step either preserves the bit or complements it, as specified
by the preceding saturated column. Since L_i is invariant as
an information set under phase shifts, p_i transforms in the
same way. In particular S_i and the event

    J_i = S_i and p_i=1/2

are phase invariant, proving the zero rates of the indicator
sequences by (14).

On S_i outside J_i record whether X_i(0) agrees with the more
probable value. Record zero elsewhere. This observation is also
phase invariant. It has zero level entropy rate, so is determined
almost surely by its own strict level past by the conditional
entropy formula for the rate. That past is included in L_i.
The agreement is therefore determined by L_i, forcing p_i to
be zero or one off J_i on S_i.

At a distinguished doubling the conditional bit remains fair
given L_i and the original marks by Section 5. In particular
such a doubling cannot occur on a set where the unmarked
conditional bit is determined. The original marks have
probability 1/g at a fixed level by the definition of the new
law. This proves the density assertion.

The additional conditioning on P_σ preserves fairness on J_i.
Indeed the chain rule argument of Section 10 applies to the
increasing L_i here. For any finite list from P_σ its k level
translates have entropy o(k) by (14). The conditional mutual
information of the bit at i with the list there given L_i is
therefore zero by stationarity.

### Which lower information is needed?

The event S_i, the event J_i and the bit on S_i outside J_i
are all measurable from the lower trajectories. Approximate
these three observations by finite windows and translate the
windows forward far enough to use only nonnegative phases.
The two events are phase invariant. On the deterministic event
bring the bit back to phase zero using the known flips at
the intervening phases. The resulting errors can be made
arbitrarily small. All these future lower observations follow
from the single lower row at phase zero by the triangular rule.

On the complement of S_i there are positive nonfalls at the
preceding level arbitrarily far back. Indeed the event of a
first such phase has probability zero by stationarity. The
same applies to zeros, which occur in every column. This last
fact follows by lifting from a lower binary marker since a zero
gives a flip, hence a zero in the lift. Starting at a zero
before a positive nonfall, the synchronization proof of
Section 2 now determines the current value. This uses the
lower **past**. Repeating at every phase gives the whole
unsaturated lift. At a saturation the single bit and L_i
give the whole lift by the flips, proving the conditional
entropy identity by the chain rule.

## 13. Recovering older phases through several markers

The ambiguity test in Section 9 also controls dependence
on the **left** of the phase window from Section 11.
Use the marked law of Section 5 with D supplied and choose
the phase parity so that the odd phases are as in Section 4.
Write

    B_j(s) = X_(M_j)(s),
    F_j(s) = information in X_i(s) for i≤M_j, together with D.

By Section 5 this is also the information in B_j from phase
s onward, together with D. At phase one use the row through
marker k. For each integer l≥1 let U consist of the l earlier
paired bits of marker zero at phases 1−2l, 3−2l, ..., −1.

**Theorem.** The probability that the observed row leaves
more than one possibility for U is at most

    Pr(Binomial(k,1/2) < l).                                 (15)

In particular one can go back (1−δ)k phases up to rounding
with exponentially small probability of ambiguity for each
fixed 0<δ<1. If h denotes the phase entropy rate in (4),
and η the level entropy per marker of the phase-one row given
D, then

    η ≥ 1+h,                h ≥ 1/(2g−5).                    (16)

The first inequality requires information even beyond all
the independent marker choices.

### Choosing the phases upwards

Suppose s is odd. The following sufficient condition allows
going backwards two phases while descending one marker.

    B_j(s−3)=1    implies    F_(j+1)(s+2) determines F_j(s).

Indeed take phase s+1 as the old phase in (9). The old bit
at marker j must be the same in all histories compatible with
the observation at s+2, since even a single history satisfying
the condition rules out disagreement. The gap supplies the
22 sites required by (9). Apply (5) to recover the preceding
row through marker j. The bit at s agrees with the bit at
s+1 by pairing. Thus (5) recovers the row through that marker
one further phase back. Without the sufficient condition we
always have F_j(s) contained in F_(j+1)(s).

Start at s=1−2l. For j from zero to k−1 increase s by two
when the sufficient condition holds and otherwise leave it
alone. Each trial is fair conditional on D and all previous
trials. The phase tested is a function of the lower trajectories,
and the parity choice preserves fairness by Section 10.
If at least l trials succeed, the final s is at least one.
Its row is known through marker k by forward iteration of T.
Use the chosen steps in reverse. This proves unique recovery
in every successful history, without needing to know which
steps succeeded to test for ambiguity. The independent trials
prove (15).

### Two entropy estimates for the row

By stationarity under recentering,

    H(F_k(1) | F_0(1)) = kη.

This is finite by the finite-mean block estimate of Section 7.
In F_k(1) the k new marker bits are independent and fair even
given U and F_0(1). The conditional entropy of U given F_0(1)
is 2lh by the reverse chain rule for the paired process. Its
remaining entropy given F_k(1) is at most l times (15). Take
l=floor((1−δ)k/2), let k increase and then send δ to zero.
This proves the first inequality in (16).

For an upper bound take the following number of paired bits at
marker k starting at phase one.

    N = 3 + sum_(j=0)^(k−1) (D_j−2).

These give the whole row interval from marker zero through
marker k. At one gap d, having d+1 paired bits is enough for
the interval. Indeed an entry r levels above its lower endpoint
is at most r+1 and needs at most 2(d−r)+r+2 ordinary bits by
Section 3. Section 11 then supplies the next paired window
with loss d−2, proving the assertion inductively.

For clarity, let h(D) be the per-phase entropy rate at fixed
gaps before pairing, with E h(D)=h. This rate is the same at
successive markers almost surely. It cannot increase on going
to the lower one, by the finite window rule, and the two
rates have the same distribution by recentering. At fixed D
the paired block entropy per bit converges to 2h(D). We may
use this convergence also for random N in the averaged bound
after dividing by k. Indeed after recentering on marker k the
length still tends to infinity, and N/k is uniformly integrable.
For the latter claim truncate the gaps at a fixed constant.
The discarded terms in N/k have expectation bounded by the
one-gap tail expectation, uniformly in k. Consequently

    1+h ≤ η ≤ 2 E ((D_0−2) h(D)).

The entire argument also applies after reweighting by any
bounded positive function of h(D), with normalization. This
preserves recentering, phase stationarity and the independent
choices given D. Use weight 1/(h(D)+δ) and cancel the
normalization. The upper side is at most 2(g−2). Letting δ
decrease to zero gives E(1/h(D))≤2g−5. Convexity proves (16).

## 14. Overtaking zeros

The rightmost phase needed in a predecessor computation is
itself a useful path. Its displacement has a logarithmic
saving on average over the two marker orientations. In the
law of Section 5 with the notation of Section 13 put

    b(d) = ceil(log₂(d+4)) − 2.

**Theorem.** The phase entropy at fixed gaps satisfies

    E(1/h(D)) ≤ 2g − 1 − E b(D_0).                           (17)

In particular this gives h≥1/(2g−6) for gaps of at least
62 levels. The estimate applies also under conditioning on
any event of D invariant under recentering.

### A deterministic pair of strips

Start at a binary marker column B and take d further lifts
to another marker. Use the parity and pairing of Section 4.
Number these columns 0 through d, and write them as X_i.
Take an odd phase s and put p_0=s. To obtain p_i, scan in X_i
starting at p_(i−1) and stop just after the first change.
This is the rightmost inspection for one predecessor query.
The map on phases is nondecreasing. Thus any prefix from s
through p_d at the top recovers all entries at phase s in
the strip, by truncating as in Section 3.

The last scan ends at an odd phase, determined by the
column just below the top marker since either direction
of a binary flip gives the same stopping phase. Set

    K = (s+2d−p_d)/2.

This is the saving in paired bits. Take **any** two such
strips, with complementary initial columns and the same d.
The rest of the columns may differ. We will prove

    K_0 + K_1 ≥ b(d),                                        (18)

where the subscripts distinguish the two strips.

### Crossings in one strip

Write v=B(s), and let e_i count the scans up to and including
step i ending on a drop. The predecessor formula telescopes to

    p_i + X_i(p_i) = s + v + 2i − e_i.

In particular 2K=e_(d−1)+1−v≥0, using the final binary flip.
Start a zero at z_0=s+2r+1 for any r≥0 with B(s+2r)=0.
Use [zero transport](height-queue.md#5-queue-boundaries-as-paths-of-zeros)

    z_i = z_(i−1) + X_i(z_(i−1)).

It stays a zero, moving by zero or one, with no move at step
one since X_1 at that even phase is twice the old bit. For
r<d/2−K we have z_d≤s+2r+d<p_d. Take the first crossing i
at which p_i>z_i.

The constant part of the scan in X_i contains z_i, so it
consists of zeros and ends with a rise. The old column
descends strictly from p_(i−1) through p_i−1. Its zero at
z_(i−1) must therefore be at p_i−1. Thus

    z_(i−1) = z_i = p_i−1,            X_i(p_i) = 1.

The index i must be even. In fact at an odd level there
are no flats, so a crossing would require p_(i−1)=p_i−1
even and X_(i−1)(p_(i−1))=0. For i=1 this contradicts the
odd start. Otherwise the previous scan must have ended on
a drop to zero. This forces X_(i−2)(p_(i−1)−1)=0, impossible
at an odd phase of an odd level.

Hence p_i is odd by the parity of the old zero. The cost
at this crossing is an integer

    c = (s+2i−p_i)/2 = (e_i+1−v)/2 ≤ K.

If i=d the last step was a rise so e_i=e_(d−1) as required.
Successive crossings at distinct steps have **strictly
increasing** costs starting at one or more. To see this,
recall from Section 11 that the heights X_j(p_j−1) just
before the final rises cannot decrease across consecutive
scans ending in rises. After a crossing the next such height
is positive since p_i is odd and the next column has odd
level. So there must be a drop before another crossing,
and integrality gives strict increase. If v=1 the first
scan is already a rise from height one and also requires
a drop before the first crossing. If v=0 positivity of c
follows directly by integrality.

At the crossing, 0≤z_i−z_0≤i−2 since both the first and
the crossing steps stayed still. Thus a step of cost c
can account only for paired offsets in the interval

    i/2−c ≤ r < i−c.                                         (19)

### Covering the paired offsets

Put L=K_0+K_1. Each offset r gives an old zero in one of
the strips. Thus their crossing intervals together cover
the integers from zero up to but excluding d/2−L. Within
each strip the right endpoints i−c increase strictly,
since a cost increase between crossings is half the increase
in the drop count. Order both lists together by right endpoint.
Before each crossing insert empty slots for any skipped
positive costs on its own list, then append empty slots
through K_0 and K_1. There are L slots and any crossing
in slot j has cost c≤j.

Starting with R=0, use each interval reaching the end of
the covered prefix to extend that prefix. An interval whose
left endpoint exceeds R cannot yet help. If a later interval
covers R it passes the skipped right endpoint as well.
By (19) an extension has i/2−c≤R, so the new prefix has
length at most 2R+c≤2R+j. Empty slots also obey this bound.
Iteration gives

    d/2−L ≤ sum_(j=1)^L j 2^(L−j) = 2^(L+1)−L−2.

This proves (18). The [path calculation](mass_kernel_markers.py)
and [tests](mass_kernel_markers_test.py) check these crossing
intervals, the reconstruction by truncation, and (18) on
paired periods through eight with up to forty further lifts.

### Using the variable windows

Start at phase one and concatenate the scans through k gaps.
Let W_j be twice K in gap D_j, the number of ordinary phases
saved. The incoming phase at marker j is known given D and
all strictly lower trajectories, since the final scan into
that marker is independent of its bit. Given this information
the two orientations are equally likely by Section 5. Thus for
any positive integer a, (18) implies

    E(min(W_j,2a) | D, trajectories below M_j) ≥ min(b(D_j),a).

Indeed the two savings sum to at least twice b(D_j) before
truncation. Each W_j is known strictly below the next marker.
Subtracting the conditional means gives bounded martingale
differences. The sum of their variances is at most 4ka².
Consequently for any fixed ε>0, with probability tending to
one the final phase is at most

    1 + εk + sum_(j=0)^(k−1) (2D_j−min(b(D_j),a)).

Supply this prefix rounded up to whole paired bits, and a
flag for failure. On failure also supply the full prefix
through 1+2 sum D_j. The expected extra cost is o(k) by
uniform integrability of the average gaps, as in Section 13.
In both cases truncation recovers the whole row interval
through marker k. No list of the individual savings is needed.
The paired entropy estimate of Section 13 now gives

    1+h ≤ η ≤ E ((ε+2D_0−min(b(D_0),a)) h(D)).

Let ε decrease to zero and a tend to infinity. Applying the
same reweighting by 1/(h(D)+δ) as in Section 13 proves (17).

## 15. Two earlier pairs

The backward recovery of Section 13 can average **two**
ordinary phases per marker. This strengthens the entropy
bounds to

    η ≥ 1+2h,           E(1/h(D)) ≤ 2g − 2 − E b(D_0).         (20)

Use the same parity convention, again with at least 22 levels
per gap. The following finite tests concern possible histories
at a binary marker and the next 21 levels.

### A ten-bit test

Observe these 22 levels and the lower levels at an odd phase t.
List the ten preceding paired bits of the marker, most recent
first, at phases t−2,t−4,...,t−20. For p=1,2 let S_p be a
set of necessary words for a second history to agree on the
observation but have its first different paired bit at position p.
The [calculation](mass_kernel_markers.py) gives sets with

    |S_1|=14,       |S_2|=98.

For each w in S_1 its bitwise complement is outside S_1.
Moreover putting **either** bit before the first nine entries
of that complement gives a word outside S_1 and S_2.

Here is the complete construction. Call t−2p+1 phase zero,
an even phase with opposite marker bits in the two histories.
In the next column C the two strings on phases 0 through
2p−1 are then

    01, 21                  for p=1,
    01(2v)1, 21(2v)1        for p=2,

where v is the common more recent paired bit in the second
case. Lift both columns one level at a time through the 22
levels, counting the marker itself. Try all initial heights
from zero through one plus the previous initial height. At
odd levels use even heights, and if the previous initial height
is odd take exactly one more by Section 4. Use (2) to fill
each column. Retain only pairs agreeing at the end but not
throughout the string. Indeed all subsequent phases agree by
forward iteration from the observation. Agreement on the
string as well would recover identical marker bits at phase
zero using (1).

The two phase-zero rows start with 00 and 12 respectively.
For each row separately use the three carry classes in (5)
to step back twenty times, discarding the rightmost site each
time. As in Section 9 reject negative heights, wrong phase
parity at odd levels and marker heights above one. One may
prune a partial pair at any even width m if either row fails
already at m−2 steps. If both final rows survive, retain
the marker lists from **each** history. Start with v when
p=2, append the phase-zero bit, then take marker values at
phases −2,−4,... until ten bits are present. This constructs
S_p. The [checks](mass_kernel_markers_test.py) verify the
counts and both complement exclusions.

### An adaptive advance

At marker j let the desired odd phase be s. Use a word w of
ten marker bits beginning at s and going backwards by pairs.
Choose an advance r in pairs by these rules in order.

* If w is in S_1 take r=0.
* Otherwise put the bit at s+2 before the first nine entries
  of w. If this word is in S_1 or S_2 take r=1.
* In the remaining case take r=2.

Then F_(j+1)(s+2r) determines F_j(s). For r=1 the observation
excludes disagreement at its preceding pair. For r=2 it
excludes disagreement at either of its preceding pairs.
In both cases (5) recovers the corresponding earlier rows
through the marker using these old bits and their pairing.
This determines the desired row uniquely among compatible
histories without needing a record of the advances.

Given D and all lower trajectories, the two complementary
orientations have equal probability. Their advances sum to
at least two by the complement exclusions. As in Section 13
start at s=1−2l and use the advances successively. These
phases are determined before seeing each fresh orientation.
For l=floor((1−δ)k) the sum of k advances reaches l with
probability tending to one by the bounded martingale
difference estimate of Section 14. The same proof as for
(15) now gives η≥1+2h. Apply the upper estimate and
reweighting of Section 14 to obtain (20).

## 16. Comparing the first different rank

The saving in Section 14 can be made deterministic, in **paired**
bits for every strip. For even d>0 set

    m = d/2,       c(d) = 1 + ceil(log₂ m).

**Theorem.** Suppose a binary marker is d levels above another.
For L≥1, the first L+d−c(d) paired bits of the upper marker
starting at phase one determine both of the following.

* The first L paired bits of the lower marker.
* Every entry in the strip at phase one, including both markers.

The [algorithm](mass_kernel_markers.py) uses O(d²(L+d)) operations
on integers of O(log(L+d)) bits. The [checks](mass_kernel_markers_test.py)
compare the reconstruction to direct predecessors on all upper
paired periods through eight and gaps through eighteen.

### Ranks at odd levels

For a paired marker y, write its odd-level lift as

    C(y)_(2j−1) = 1,          C(y)_(2j) = 2 y_j.

Here y_j is the bit of the pair at phases 2j−1,2j. Use (2) to
check the lift. The two markers give the initial and final
columns of a sequence A_t starting at the upper C(y), taking
A_(t+1)=H² A_t through t=m−1. For each column A, put

    n(s) = (s+A(s))/2,        z_i = max {s : n(s) ≤ i},
    Q_i = 2i−z_i.

Thus rank i stands at phase z_i. The ranks at phase s are
n(s) through n(s+1)−1. The profiles are bounded in a fixed strip,
so these maxima exist. For C(y) we have Q_i=y_i. Use the ranks
without spatial drift, q^t_i=Q_(i−t) for A_t. Then

    q^(t+1) = G q^t,

by the [paired rank formula](cyclic-fuss.md#5-the-erasure-tree).
Writing x=q^t and v=q^(t+1), the rule is

    v_i = x_i           if x_i < x_(i−1),
          v_(i−1)+2     otherwise if x_i=x_(i−1) or x_(i+1)=x_i+2,
          x_i−1         otherwise.                             (21)

These are local equalities and also apply in the limits of
Section 5. All ranks are nonnegative, with upward steps at most
two. The decrease at a fixed rank is at most one per tick, since
in positions a particle moves right by at most one. Equivalently
apply (21) from a drop on a finite circle, then pass to limits.
Thus with u=m−t ticks left, terminal binarity gives

    q^t_i ≤ u+1,             A_t(s) ≤ u+2.                      (22)

Indeed rank n(s)−1 has position at most s−1. Also, a block of r
consecutive ranks of height at least two needs at least r more
ticks before binarity. By (21) every rank in it except possibly
the leftmost remains at least two after one tick.

### Following a difference

Take two strips with different answers. Stop at the first t
when their A_t differ at phase one or two, or at t=m if earlier
columns agree at those phases. This suffices since the even
column H A_t at phase one uses only those two values. In the
second case the terminal columns must differ within phases 1
through 2L. At every step through the stop let p≥1 be the first
phase where the two current odd columns differ, and put

    h = min A_t(p),          r_t = (p+h)/2.

Such a p exists, since agreement on a whole right half-line
would give agreement at every later tick by (1). Call the side
with the larger value at p high. Rank r_t on that side is at
phase at most p−1, giving rank height at least h+1. Consequently
h≤u. If the stop is T,

    r_T ≤ L + floor((m−T)/2).                                 (23)

At the top r_0 is the first different paired bit. We will show
that r_t decreases by at most two per step and a decrease by
two has a further cost.

Suppose t<T, so p≥3. Write A for the current odd column on
each side, B=H A and V=H B. The first difference in B is at
j=p−1. Its smaller value w there is h on a drop to h in A and
h−1 otherwise. The high side stays high. If V differs at j−1,
that difference extends to the left precisely through any
preceding flats in B, up to phase one. Each backward extension
raises both values by one. Thus

    2r_(t+1) = j−1 + min V(j−1) ≥ j−1 + w−1 ≥ 2r_t−4.

The first inequality uses B(j)−1 as a lower bound for V(j−1)
on a rise in B, and B(j) on a drop or flat. For a flat use
V(j)≥B(j)−1. If V agrees at j−1, it agrees also to its left,
so 2r_(t+1)≥j+min V(j)≥j+w−1 by monotonicity of s+V(s).

For equality r_(t+1)=r_t−2 both sides must rise at j in A
and at j−1 in B. In particular w=h−1>B(j−1), and the high
side remains high. Put k=r_t+t in its undrifted ranks x. Then

    x_k = x_(k−1)+2,          x_(k−1) > x_(k−2).

Indeed ranks r_t and r_t−1 are both at j in the current phase
coordinates. If rank r_t−2 is not there, only one of these
ranks is shared at j with the other column, giving h=A(j)+1.
Then B(j−1)<A(j) requires a rise into A(j), placing rank r_t−2
at j−1. These relations give both assertions. By (21),

    v_(k−1) = v_(k−2)+2,         v_k ≥ x_k−1 ≥ 2.

This fastest decrease is impossible at t=0 since x is binary.
A run of a≥1 fastest decreases produces **a+1 consecutive
ranks at least two** in one side. Each new step adds a rank
on the left since k decreases by one. The two ranks just
checked include the previous left endpoint, and the rest of
the block stays at least two by (21). The high side is the
same throughout. Therefore each such run ending with u ticks
left has a+1≤u.

### Counting runs

Let b be the number of steps through T with decrease less than
two and put u=m−T. We have

    r_0 ≤ L + 2m − b − ceil(3u/2).

Read back from the stop, starting with u remaining ticks. Each
of b groups prepends a possibly empty fastest run followed in
this reading order by one slower step. This exhausts the steps
since the initial step is slower. When v ticks remain, a group
increases v to at most v+max(0,v−1)+1=max(1,2v).
If u=0 this gives m≤2^(b−1). If u≥1 it gives m≤2^b u,
and ceil(3u/2)≥1+ceil(log₂ u). In either case

    b + ceil(3u/2) ≥ c(d).

So the upper columns already differ within the stated prefix.

### Reconstruction without a continuation oracle

Try the 2^(1+c(d))=O(d) possible tails extending the supplied
prefix to N=L+2m+1 paired bits. Complete each to a nonconstant
periodic word of odd period, appending 01 and one more zero if
needed. Such a period cannot collapse by the
[period-loss rule](cyclic-fuss.md#2-a-permutation-with-lengths).
Compute the columns A_t and H A_t in each trial. Reject violations
of A_t(s)≤u+2 at phases one and two, and any terminal prefix
through phase 2L outside the form C(y). The remaining trials
have definite answers, possibly different.

All these local checks are safe. If two completions of one
N-bit word differ at phase s in A_t, then

    s + min A_t(s) + 4t > 2N                                 (24)

by Section 3 applied to the smaller value. Hence any true
completion passes the same checks as its trial and gives the
same answer. This uses s≤2 and A_t(s)≤u+2, or s≤2L and
A_m(s)≤2, for the true completion.

For two surviving trials giving different answers use the same
first differences through T. The argument for r_(t+1)≥r_t−2
did not use terminal binarity. The local checks give
r_T≤L+u+1, where u=m−T. Hence r_t+2t≤N throughout the comparison.
By (24) all phases before each first difference, its smaller
value and which side is high remain unchanged under **any**
completion on either side. For the earlier phases use the
monotonicity of s+A_t(s).

If h>m−T at a stop with p≤2, reject the high trial by (22).
Otherwise (23) holds. The counting argument then forces some
fastest run with a+1>v at v remaining ticks, since the two
trials agree on the supplied prefix. Reject the high trial in
that run. The same high ranks would be forced on every true
completion of its N bits, even keeping the other trial fixed.
The algorithm can use either violation as soon as found.

Keep a stack of guesses all giving one answer. A new surviving
guess giving that answer joins the stack. For a different
answer compare with the last guess, discarding the loser until
the new guess loses or the stack is empty. Insert the new
guess if it survived. A true guess is never discarded, so the
final common answer is correct on the promise. There are O(d)
trials and comparisons, each taking O(d(L+d)) operations even
recomputing the columns of a stored guess.

### Entropy

For the law of Section 5 with gaps at least 22, Section 15 and
the deterministic prefix estimate give

    E(1/h(D)) ≤ 2g − 2 − 2 E c(D_0).                           (25)

Indeed concatenate the windows for k gaps starting with L=1.
The row through those gaps is read from 1+sum_j (D_j−c(D_j))
paired bits at the top. The upper entropy estimate and
reweighting of Section 13 apply directly, with η≥1+2h.
For gaps at least 106, this yields h≥1/(2g−16).

## 17. First times that the high ranks fall to one

The interval estimate in Section 16 can be improved using the
order in which the ranks first decrease to one. Define

    F(t) = t − [t≥7] − [t≥15] − [t≥20] − [t≥28].

**Lemma.** In a strip as in Section 16, a block of consecutive
ranks of height at least two at t ticks before the terminal
binary profile has length at most F(t).

The extra four restrictions use a finite calculation. Here we
use only the lower marker and the T histories through the
interval. We can take extra lifts above the strip when needed,
either in the two-sided law or by the cyclic lift construction
of Section 2, allowing a doubled period.

### Order of the first decreases

Index the profiles from the binary end by x^0,...,x^t, so
G x^(j+1)=x^j. Suppose all the ranks in the block are at least
two in x^t. For each rank i in the block, let j_i be the last
j<t with x^j_i at most one. This exists by binarity.
At this index the rank has value one and at j_i+1 it has value
two by the unit decrease bound. For consecutive ranks i,i+1,

    j_i > j_(i+1).

Otherwise at index j_(i+1)+1 both are at least two, so the
second stays at least two on returning to index j_(i+1) by
(21), a contradiction. Thus the chosen indices are distinct.
Read j=0,...,t−1 in order. Each chosen index marks one event,
processing the ranks from right to left. Call the other indices
skips. We test for t−s high ranks using exactly s skips.

### A row moving by two phases on each skip

Use odd columns A_j and their even predecessors B_j=H A_j,
now numbered upwards from B_0 at the lower marker. Take i to
be the next rank to process and set

    p = 2(i+j)−1.

On an event decrease i by one. Thus p stays fixed on events
and increases by two on skips. After the last event keep using
the rank one before the block. The following conditions refer
to the phase and rank before processing index j.

* On an event x^j_i=1. The rank stands at phase p and the
  previous rank cannot stand there because its value would be
  negative. Thus A_j(p)=1 with a rise into A_j(p+1), giving
  B_j(p) positive and odd.
* Once any event has occurred, rank i+1 is at least two at
  index j. Its position is at most p+1. Counting ranks before
  p+2 gives A_j(p+2)≥3. This also applies at j=t.
* Immediately after an event we have B_j(p)≤1. Indeed the
  preceding odd column was one at p, so B_j(p)≤2. Equality
  forces B_j(p+1)=1 and then A_j(p+2)≤2, a contradiction.

For the [enumeration](mass_kernel_release.py) store at phase p
all heights from B_0 through A_(j−1), the number of skips, and
whether the preceding index was an event. Start empty. Try all
entries B_j(p),A_j(p) satisfying the unit upward bounds,
A_j(p) odd, and B_j(p)≤1 at the marker or just after an event.
Use the first condition above when taking an event. For both
choices compute the row at p+2 by applying T twice and test the
second condition when applicable. In these two steps the first
pair is initially (b,1), then (b,2b), then (b′,1) by the marker
rule. The last A entry when j≥1 does not depend on b′. On a
skip keep the new row with either b′ and on an event keep the
original row with its two appended heights.

On every append also apply the backward test of Section 9.
Take all three carry classes in (5), shorten the row by one
on the right, and reject negative heights, incorrect odd-level
parity or a first entry above one. Check the first two entries
when present using the marker rule just given, including bit
agreement from an odd phase to the next even one. Iterate down
to a single entry. At least one path must survive. No joint
consistency of these separate backward tests is needed.

After t steps require s skips. Try a final pair B_t,A_t as
above, without another event or skip, then r further pairs
at the same phase subject only to the upward bounds, parity
and the backward test. The table counts states after merging
duplicates. Peak and total count the t ordinary stages. The
last two columns count states with s skips before the final
pair and those admitting the required extension.

| t | s | r | Peak | Total | Before | Survive |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 0 | 0 | 1 | 7 | 1 | 0 |
| 15 | 1 | 4 | 15 | 117 | 4 | 0 |
| 20 | 2 | 6 | 117 | 1251 | 28 | 0 |
| 28 | 3 | 0 | 764 | 9965 | 0 | 0 |

Each row excludes t−s consecutive high ranks and therefore
also a longer interval. At any earlier time each extra tick
can increase the maximum length by at most one by (21). This
proves the lemma. The [checks](mass_kernel_release_test.py)
verify the table and compare to direct lifts from binary
profiles of width through eight.

### The improved prefix length

Define W_0=0 and iterate

    W_(i+1) = W_i + max(1,F(W_i)).

The sequence starts 0,1,2,4,8,15,28,52,100,196. Put

    c_*(d) = min {i : W_i ≥ d/2}.

In the theorem and (25) of Section 16 we can replace c(d)
by c_*(d). In particular c_*(106)=8, so for gaps of at least
106 we get h≥1/(2g−18).

Indeed the lemma strengthens the bound on a nonempty fastest
run to a+1≤F(v) when v ticks remain after it. Thus each group
in the backward count increases v to at most v+max(1,F(v)).
Starting from the stop with u ticks left, we have
u≤W_(ceil(3u/2)). The recurrence is nondecreasing. After b
groups this gives

    d/2 ≤ W_(b+ceil(3u/2)),

as required. The comparison algorithm uses this stronger run
test to eliminate a trial. The order of work is unchanged since
W_i=4+3·2^(i−3) for i≥6.
