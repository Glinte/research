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
