# A single current is a Bernoulli isomorphism at criticality

Let Q be the [co-moving binary update](cut-time-current.md) on an
independent fair row on the whole integer line. Observe

    u(t) = 1 - c_0(Q^t w)        for all integer t.

**Theorem.** This is a measurable isomorphism between Q and the
two-sided fair Bernoulli shift. In particular its entropy is one
bit per step. The entire half-row through site zero at time zero
is measurable using just u(t) for t<0.

The [independent-bit theorem](cut-time-bernoulli.md) gives the
forward law and almost sure invertibility of Q. Here we prove that
observation loses no information at the critical density, where
there are no permanent strict descending records on the two-sided
walk. The proof uses temporary records and a coupling across scales.
It gives no finite worst-case decoding horizon, and concerns a
moving observation, so it is consistent with the [zero entropy
of the fixed-cell geometric dynamics](critical-records.md).

## 1. A temporary record and an exact reset

Write w_i(t) for site i at time t. Consider the event at a negative
integer time s that w_0(s)=0 and its height is strictly below those
at the preceding 1-s zero sites. Here binary height has increments
2w_i-1 and heights are taken after a bit. Call this a marker at s.
The test uses only the left half-row through zero at time s.

A marker gives w_(-k)(s+k)=w_(-k-1)(s+k)=0 for 0<=k<=-s.
Indeed label the zeros b_i in order and take x_i=b_i-b_(i-1)-1.
With f_i=x_i [x_(i+1)=0]-[x_i>0], the block rule gives new
positions b'_i=b_i-1-f_i. Heights at the zeros have increments
x_i-1, so they can be updated by

    H'_i=H_i-f_i >= min(H_i,H_(i-1)).

A strict record over r previous zeros has x_i=0, hence f_i=0,
and still beats the preceding r-1 heights in the next row. This
proves the claim and also applies to a marker initially at any
site.

For a finite bit string v define R(v) by the following construction.
Begin with a single zero at site zero. At each step take the next
incoming symbol u_0 from v. Update the known interval through site
zero from right to left by the controlled exchange (1) in the
independent-bit proof. Use a zero as the unseen control on the far
left. Enlarge the updated interval by a new zero at its left end.
The result has length 1+|v|. By the preceding paragraph, a marker
at time s implies

    w_[s,0](0) = R(u(s)...u(-1)).                             (1)

There is an exact reset property. Integrate the increments 2v_i-1
from height zero. If the step at index d is a new strict minimum,
then

    R(v)[d+1:] = R(v[d+1:]),                                  (2)

using zero-based string slices. To prove this, append enough zeros
to v to make it a concatenation of complete temporal packets,
split at successive strict descents. Realize them by the spatial
packets in [the finite decoder](cut-time-current.md), starting at
site one. For each packet P(y) beginning at time t place
P(A^(t+1) K^(-1)y) starting at site t+1. Pad by empty packets on
a sufficiently large ring. The separator at site zero moves left
and forces the same triangle R(v). The separator at site d+1
reaches zero at time d+1, giving the smaller triangle in (2).
Both retain a zero immediately to their left throughout the
construction. This proves (2) for *all* finite input strings.

## 2. A marker with probability strictly above one half

We need the following estimate even after conditioning. Let mu be
the stationary law of the fair history, and let nu be any
time-stationary probability law having bounded density relative to
mu. There are fixed R_0<infinity and eta>0 such that, for all
sufficiently large integers L,

    nu(a marker occurs in [-R_0 L,-L]) > 1/2 + eta.            (3)

The threshold for L may depend on nu. There is no independence
assumption between different trials.

At time -T, T an integer multiple of ten, let h_i denote heights
after bit i. Define E_T by the first minimum of

    h_i,       -3T-1 <= i <= 9T/10,

occurring at a nonnegative site j. Its last bit is zero and it
beats at least T+1 preceding zero sites. Indeed the drop from the
left endpoint implies over half of the 3T+j+1 steps are zeros.
On traveling j steps to site zero it still beats the required
T-j+1 preceding zeros. Thus E_T gives a marker between -T and
-T/10.

### 2.1 A shortened trial

For a fixed small delta>0 consider the event B_T

    min_(0<=j<=9T/10) h_j
       < min_(-3T/5-1<=i<=-1) h_i - delta sqrt(T).            (4)

It is determined by the row starting at site a=-3T/5. For a
suitable constant p>1/2,

    liminf mu(B_T) >= p,       liminf nu(B_T) >= p.             (5)

Here are details. At delta=0 the fair-walk probability tends to

    (2/pi) arctan sqrt((9/10)/(3/5)) > 1/2.

Indeed put u_m=binom(m,floor(m/2))/2^m. Reflection gives u_m as
the probability of staying nonnegative for m steps. In a walk
of n steps the first minimum is at step j>0 with probability

    (u_(j-1)/2) u_(n-j).

The reversed first j steps must be strictly negative and the
remaining steps weakly nonnegative. Use n=3T/2+1 and sum over
j>3T/5. The central binomial estimate gives the integral of
1/(pi sqrt(x(1-x))) from 2/5 to 1, with integrable endpoint
bounded by the same estimate. This gives the displayed limit.

With heights anchored at h_(-1)=0, the two halves in (4) are
independent. Including h_(-1) in the right minimum does not
affect (4). By reflection the mass of any one value of that
minimum is O(1/sqrt(T)), so the delta margin costs at most
O(delta+1/sqrt(T)). Choose delta sufficiently small. Prescribing
any fixed finite cylinder of row bits changes each minimum by at
most a constant under a coupling that keeps the other bits equal.
Thus the probability difference tends to zero by the same interval
bound. To obtain the nu estimate, use the density on the row at
time -T. By stationarity and invertibility it is the same bounded
function g of that row at every T. Approximate g in L1(mu) by a
function of a fixed finite cylinder and then let the approximation
error decrease to zero. This proves (5).

Conditional on the row from a to the right, B_T gives probability
at least c>0 of E_T under mu. It suffices that when read leftwards
from a-1 the additional (3-3/5)T fair steps stay strictly above
their initial height minus delta sqrt(T). The reflection formula
gives a positive lower bound independent of large T, since the
probability of ending within a fixed positive multiple of sqrt(T)
of zero is bounded below. In particular, for **any** event C_T
measurable using that right half,

    nu(E_T and C_T) >= c nu(B_T and C_T) - o(1).               (6)

Indeed approximate the row density g by its nonnegative conditional
expectation on that half. The L1 error tends to zero as the half
increases to the entire row, so (6) holds uniformly over C_T.

### 2.2 Combine scales using the moving boundary

Take T_j=10 L 100^j for 0<=j<=k, with k a constant to be fixed.
Let A_j be the union of E_(T_i) through i=j, starting with
A_(-1) empty. For T=T_j the event A_(j-1) is determined, up to
probability o(1), by the right half of the row at time -T
starting at a=-3T/5.

In fact the [adaptive cut](cut-time-bernoulli.md) computes all
later rows to the right of a moving boundary. Its total rightward
displacement in T steps is binomial(T,1/2) under mu. With probability
tending to one it is at most 11T/20, so the first retained site
never exceeds -T/20. Every smaller trial needs bits only from
-3T/100 or farther right. The computation can set an arbitrary
answer when the retained interval is insufficient. The same
error tends to zero under nu by bounded density.

Apply (6) to this approximation of the complement of A_(j-1).
Writing a_j=nu(A_j) gives, for fixed k and L tending to infinity,

    a_j >= a_(j-1) + c (nu(B_(T_j)) - a_(j-1)) - o(1).

Consequently liminf a_k >= p (1-(1-c)^(k+1)). Choose k large
enough for this lower bound to exceed 1/2 with room to spare.
This proves (3) with R_0=10*100^k. The strict improvement over
one half comes from the speed 1/2 of the adaptive cut. Keeping
only the deterministic upper speed one would lose this argument.

## 3. Couple histories with the same current

Sample u from its doubly infinite fair law. Given u draw two
independent histories from the conditional law of the original
system. This coupling is stationary in time. The future u from
time t is independent of the joint past, where the past includes
the left half-rows of both copies at all times through t and
u(s) for s<t. Indeed for one copy the independent-bit theorem
gives this independence. Its conditional law of the past given
u therefore depends only on u before t. Taking the product of
the two such conditional laws preserves the claim.

If the two left half-rows agree they agree at every later time by
the deterministic update with common u. By stationarity these
agreement events all have the same probability and hence coincide
up to a null set. Suppose their complementary event D has positive
probability, and condition the coupling on D. Each marginal is
stationary with density bounded by 1/Pr(D), as required in (3).
At every time t, D is measurable from the joint past just
specified. Thus future u remains independent of that past under
this conditioning, and the marginal law of u is still fair iid.

By (3) and the union bound, for each sufficiently large L both
copies have a marker in [-R_0 L,-L] with probability at least 2 eta.
The two times may differ. Measure temporal heights by increments
2u(t)-1 from height zero at time -L, with the increment at t going
from t to t+1. Except on an event of probability less than eta,
all the heights back to -R_0 L are at least -C sqrt(L), with C
fixed sufficiently large by the maximal inequality for the fair
walk. Both the marker tests and this height bound refer to the
joint past through time -L.

Independently of these tests there is a fixed positive probability
that the temporal height at time -floor(L/2) is below -C sqrt(L),
by the binomial estimate. On this event some step from time -L
onward makes a strict drop below every height since -R_0 L.
It is a reset (2) for both strings in (1). Thus the left half-rows
at time zero agree on at least their last floor(L/2) sites with
probability bounded below by a positive constant, uniformly in
large L even under D. The events of agreeing on increasingly many
sites decrease to full agreement. This contradicts D.

The two conditional left half-rows therefore agree almost surely.
Equivalently each of their bits is measurable from u, since the
conditional probability of either value must be zero or one.
Independence of future u shows that only the past observations
are needed for the left half at time zero. By stationarity this
works at every integer time.

## 4. Recover the right half

Each site is zero infinitely often in the future almost surely.
If site i-1 is zero infinitely often, then at those predictable
times w_i(t+1)=u_i(t) uses a fresh fair bit by the independent-bit
theorem. The probability of only ones at all sufficiently late
such trials is zero. Consequently if i were eventually always
one, so would be every site to its left. By stationarity each
event of being eventually always one agrees almost surely with
being always one from time zero. An infinite left half of ones
has probability zero in the initial row.

Given w_i(t),u_i(t) at all times, let s be the first time at or
after t with w_i(s)=0. Site i+1 holds its value until then. Thus

    w_(i+1)(t) = u_i(s),
    u_(i+1)(t) = u_i(t) + w_(i+1)(t+1) - w_(i+1)(t).

Starting at i=0 recovers the entire right half, proving the
isomorphism. The reset, marker, finite inversion and boundary
identities have direct checks in
`python -m unittest test_cut_time_bernoulli test_cut_time_current`.
