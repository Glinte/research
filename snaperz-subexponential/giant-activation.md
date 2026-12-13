# First hits from a large pile

Start the inverse sweep I with a pile larger than k at site zero,
an arbitrary nonnegative word v on sites 1 through k−1, then zeros.
Let F(v) be the time until site k first becomes positive, and T_k the
maximum F(v). For k>=1 the two bounds below hold simultaneously.

    T_k <= 5 k²/12 + 101 k/2.                                    (A)

    a = floor((sqrt(8(k−1)+49)−7)/2)
    T_k <= k(k+1)/2 − ak + a(a+1)(a+14)/6
         = k²/2 − (2 sqrt(2)/3) k^(3/2) + O(k).                  (1)

Bound (A) counts the positions needed by many moving piles at once.
The simpler (1) improves the [triangular bound](frontier-birth.md#3-a-bound-by-the-number-of-cells-alone)
at smaller distances by counting forced pauses. The
[implementation](giant_activation.py) gives both bounds and an exact
factorial recurrence at small k.

## 1. Recurrence and silent schedules

Mark the large pile. On each tick a mark on a positive pile with
positive right neighbour stays and gains one unit if its left
neighbour is empty. Otherwise in this case its value stays constant.
With empty right neighbour the mark moves right and loses one unit,
dying if this leaves zero. These rules follow from the inverse gates.
The original mark survives through arrival. Its position and the
entire word to its right are independent of its exact initial value.
Any intervening pile larger than its distance to the target is itself
such a mark, so we may discard everything through that pile and
measure distance anew.

For F(empty)=1 the mark enters the target immediately. Otherwise,

* If v starts positive, take y=I(v || 0) and subtract one from its
  first entry. This tick is a wait.
* If v starts with zero, remove that zero and take y=I(rest || 0).
  This tick is an advance.

If y ends positive, return one. Otherwise remove the last zero, call
the result w and return 1+F(w). Distance plus intervening mass decreases
by one before any optional discard. Thus T_k is the larger of T_(k−1)
and the maximum over the k! words with v_i<=k−i, starting at T_1=1.
The shorter distance can always be realized by a second large pile at
site one. Memoization after each discard needs O(k!) words of length
at most k, with O(k) coordinate operations per word.

Each wait removes one unit of mass strictly to the right of the mark,
while an advance leaves that mass unchanged. Include the target in this
account. Thus F(v)<=k+sum(v), with equality just when the original
mark is first to reach the target. For equality all intervening piles
obey the distance bounds since a second surviving mark cannot be passed.

Read an equality trajectory backward, keeping the suffix through the
target strictly after the mark. Starting with the empty word, undo an
advance by w -> 0 || A(w), and undo a wait by w -> A(w+e_0).
These are exactly the [silent drops and pushes](carry-return-alignment.md#5-the-first-29-sites).
Conversely the leading entry after either operation distinguishes the
two cases, so reversing any such silent schedule gives equality.
Consequently their maximum push count U_k is exactly the maximum
sum(v) with F(v)=k+sum(v). In particular k+U_k<=T_k.

## 2. A forced pause after a move

Mark all initially positive piles, following the rule of Section 1.
Distinct surviving marks remain strictly ordered. When a mark moves
and leaves one unit behind, that unit carries no mark. Stop on the
first hit, even if a different mark or an unmarked pile makes it.

For each intervening site i write x_i for its initial pile,
d_i=k−i and w_i for x_i minus the final value of its mark (zero
if absent or dead). Equivalently w_i counts its moves minus its gains.
The unmarked final mass is nonnegative, so

    F(v) <= k + sum_i w_i,                w_i <= min(x_i,d_i).    (2)

Call a pile strong if its initial value is at least two. For a strong
site i let b count the consecutive strong sites immediately to its
right. Then

    w_i <= d_i − h,                 h=min(b,x_(i−1)).             (3)

Here x_0 is the original large pile. To prove (3), label the strong
marks from i through i+b as 0 through b. For j=1,...,h consider the
j-th move of each mark from b+1−j down to 0, ignoring events past
the stop. The following two facts hold.

* Each of those moves has a positive immediate left neighbour. That
  neighbour follows into the vacated site on the very next tick,
  possibly dying there.
* Except for the first mark in this descending list, each mover
  pauses on the next tick and gains one, recovering its initial value.

For the first move the left neighbour stays adjacent until the move,
since its right neighbour is positive. For later moves the preceding
round gave a pause, during which the same left neighbour caught up.
It survives up to the required move since the strong followers recover
their value on each pause. The external follower at i−1 need only make
h moves and starts with at least h units.

Now when a strong mark moves, its positive left neighbour makes the
old site zero. The mark lands positive. One tick later its landing site
is still positive since its own left neighbour was zero, even if the
mark moves again. The follower has just moved into the vacated site.
If the follower is in the list, it now faces a positive right neighbour
and has a zero on its left, giving the asserted pause and gain. This
proves both facts by rounds, with each round proceeding from right to
left. A new round can start before the preceding one has finished
farther left, since only the adjacent follower's catch-up is needed.

After h such gains the move count is at most d_i, giving (3).
If the stop intervenes sooner, every move of mark 0 except possibly
its final one has earned a gain, so w_i<=1<=d_i−h.

## 3. Adding the savings

Put a(d)=max{j>=0 : j(j+7)<=2d} for integer j. Charge each site
a(d_i) against its saving d_i−w_i in (2). Call i small if
x_i<max(2,a(d_i)). Group each small site with the following run of
non-small sites. Write c=a(d_i) at the small site.

For c>0 this site saves at least d_i−c. Its own charge and the first
following charge cost at most 2c. At every later site of the run (3)
saves at least the smaller of its charge and the number of sites
remaining in the run after it. These remaining lengths are distinct,
so all unpaid charges there sum to at most c(c+1)/2. The group balances
because d_i>=c(c+7)/2. For c=0 there are no charges.

In the initial run before the first small site the predecessor at
the start is the original large pile. The same distinct-length
argument leaves at most a(a+1)/2 unpaid, with a=a(k−1). Finally,

    sum_(d=1)^(k−1) a(d) = sum_(j=1)^a (k−j(j+7)/2)
                         = ak − a(a+1)(a+11)/6.

Substituting in (2) gives (1).

## 4. Mass lost by a suffix

For (A) allow arbitrary piles to the left of site 1. Observe any
interval of L ticks with target k empty until possibly the final
output. Give every positive pile its initial site as label. At each
tick an occupied site retaining positive mass keeps its label. An
empty site becoming positive takes the label from its left. Thus a
mark moving right can also leave a copy of its label behind. The
labels remain ordered. Keep following the original marks as before.

Write W_j for the initial mass of labels greater than j minus their
final mass. Each tick loses exactly one from this group if the two
groups of labels touch, and zero otherwise. Indeed a gate between
positive sites sends one unit left under I. A move into an empty site
keeps the mass in the same group. Thus 0<=W_j<=L.

For 1<=i<k put d_i=k−i, and also put d_0=k. Write

    D_j = binom(d_j,2) − W_j,
    δ_i = D_(i−1) − D_i = d_i − (initial − final mass of label i).

If mark i makes Q_i moves and receives G_i gains through the interval
or its death, δ_i>=d_i−Q_i+G_i>=0. This holds since the final mass
includes any surviving mark. An initially empty site has δ_i=d_i.
The following claim implies (A) since at a large initial pile on site
zero we have L=F(v)=W_0+Q_0 and Q_0<=k.

**Claim.** Every such interval satisfies

    D_0 >= k²/12 − 50k.                                         (4)

Use induction on k, including the empty suffix at k=0 with deficit
zero. The result is automatic through k=600. Suppose it fails. Then
L>=W_0>5k²/12. Consider m=floor(k/5), and define

    s_i = d_i/k,      e_i = min(δ_i,d_i)/k,
    E_j = sum_(1<=i<=j) e_i/k,       E=E_m,        E*=3/100.

Applying (4) to the shorter initial suffixes gives

    E_j <= (1−s_j²)/12 − 50j/k²,      1<=j<=m.                    (5)

In particular E<=E*.

## 5. Space required by surviving marks

Take 0<=u<=1/5 and t=floor(k²(u−u²/2)). For a mark i<=m, stop
temporarily at time t or at its death, whichever comes first.
Write τ for this time, Q for its move count so far, and r=d_i−Q.
The labels greater than i are exactly the piles strictly to the
right of the mark, counting its empty destination at death as its
position. They have lost τ−Q units so far, one per wait. Their
remaining loss is bounded by the induction hypothesis on the
suffix at distance r at time τ. Hence

    binom(d_i,2) − D_i = W_i <= t−Q + binom(r,2) − r²/12 + 50r.

Since D_i<=D_0−k² E_i and (4) fails, this implies

    5r²/12 >= d_i²/2 + k² E_i − k²/12 − t.

The first two terms on the right decrease with i, by the clipping
in e_i. Substitution of i=m yields

    r/k >= R_E(u) = sqrt((6/5)(16/25 − 1/6 + 2E − 2u + u²)).

In particular 0.36<R_0(1/5)<=R_E(u)<=4/5<=s_i. If e_i<R_E(u), the mark
must survive through t, since death by then would imply δ_i>=r.

Every surviving mark has Q>uk/s_i−2. Indeed at distance d the
mark can wait at most d−1 times in a row since each wait shortens
the positive run on its right by one. Thus

    t < (Q+1)d_i − Q(Q+1)/2.

If Q<=v−2 for v=uk/s_i, the right side is at most
k²(u−u²/2)−d_i+3v/2−1<t, since v<=k/4.

For two surviving marks, the length plus mass of the open gap
between them increases from time zero to time t by Q−G for the
right mark, using its moves and gains so far. Indeed the mass to
the right of either mark decreases by t minus its moves. Subtract
the two identities and remove the right mark's own mass. Adding
the change of gap length gives the formula.

Consequently each i with e_i<u/s_i−2/k needs an extra empty or
occupied site between it and the preceding surviving mark, if
there is one. It survives by u/s_i<=1/4, and Q>δ_i>=G makes the
gap nonempty. Define

    B_1(u) = #{1<=i<=m : e_i>=R_E(u)},
    B_2(u) = #{1<=i<=m : e_i>=u/s_i−2/k}.

At least m−B_1 marks and m−B_2−1 extra sites must fit between
uk−1 and k(1−R_E(u)). Using m>=k/5−1 gives

    k (R_E(u)+u−3/5) <= B_1(u)+B_2(u)+5.                       (6)

## 6. Counting over all the observation times

Integrate over 0<=u<=1/5. Each i contributes to the integral
of B_2 at most min(1/5,s_i e_i)+2/k. Its contribution to B_1 is
at most max(0,s_i e_i−1/5), since

    s_i R_E(u) >= (4/5) R_0(u) >= 2/5−u

by concavity and the two endpoints. Also

    R_(E*)(u) − R_E(u) <= 3(E*−E)

by subtracting squares and using R_(E*)(1/5)>0.45 and
R_0(1/5)>0.36. Now (6) gives

    integral (R_(E*)(u)+u−3/5) du
      <= (3/5) E* + sum_(i=1)^m (s_i−3/5) e_i/k + 7/(5k).

The weights s_i−3/5 decrease and are at least 1/5. By partial
summation we can use the prefix bounds (5) in place of E_i.
The corrections −50i/k² subtract at least 10m/k²>7/(5k).
The main part (1−s_i²)/12 is the integral of (1−z)/6 from
zero to i/k. Bounding the weights above by 1−z−3/5 on each
corresponding interval and extending to 1/5 gives an upper bound

    (3/5) E* + integral_0^(1/5) (1−z−3/5)(1−z)/6 dz
      = (1−(4/5)^3)/18 < 0.02712.

But R_(E*)(u)=sqrt(16/25−(6/5)(2u−u²)) is concave. At
u=0,1/20,2/20,3/20,4/20 it is at least
0.800,0.723,0.641,0.554,0.456 respectively, by squaring.
Integrating the four chords gives at least 0.02730 for the
left side. This contradiction proves (4) and hence (A).

## 7. Packed consequence

Use the [alignment theorem](carry-return-alignment.md) with its
notation i=k+r and n>=3i. The r drops and 2k pushes form a silent
schedule, giving r+2k<=T_r. Thus (A) forces

    r >= sqrt(24k/5) − O(1).

Together with the same Catalan estimate, every site through

    log_4 n + sqrt((24/5) log_4 n) + (3/2) log_4 log_4 n − O(1)

sees the full packed period. This is a lower bound on how many sites
see that period. It gives no upper bound on the period itself.

Run `python -m unittest test_giant_activation`. The tests trace every
mark for all words of length through five on 0,...,4 and longer
samples. Through k=8 the exact T_k are 1,3,6,9,13,18,23,29 and the
equality maxima agree with an independent forward schedule search.
The tests also check the label and gap identities on all five-site
words over 0,...,3 and the chord comparison in rational arithmetic.
