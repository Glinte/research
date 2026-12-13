# First hits from a large pile

Start the inverse sweep I with a pile larger than k at site zero,
an arbitrary nonnegative word v on sites 1 through k−1, then zeros.
Let F(v) be the time until site k first becomes positive, and T_k the
maximum F(v). For k>=1,

    a = floor((sqrt(8(k−1)+49)−7)/2)
    T_k <= k(k+1)/2 − ak + a(a+1)(a+14)/6
         = k²/2 − (2 sqrt(2)/3) k^(3/2) + O(k).                  (1)

The improvement over the [triangular bound](frontier-birth.md#3-a-bound-by-the-number-of-cells-alone)
comes from forced pauses inside consecutive groups of large piles.
The [implementation](giant_activation.py) gives (1) and an exact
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

## 4. Packed consequence

Use the [alignment theorem](carry-return-alignment.md) with its
notation i=k+r and n>=3i. The r drops and 2k pushes form a silent
schedule, giving r+2k<=T_r. Thus (1) forces

    r >= 2 sqrt(k) + (4/3) k^(1/4) − O(1).

Indeed r>=2 sqrt(k) by the triangular bound. Substitution of
r=2 sqrt(k)+u for 0<=u<=2 k^(1/4) gives the claim, and larger u
already suffices. Together with the same Catalan estimate, every
site through

    log_4 n + 2 sqrt(log_4 n) + (4/3)(log_4 n)^(1/4)
            + (3/2) log_4 log_4 n − O(1)

sees the full packed period. This is a lower bound on how many sites
see that period. It gives no upper bound on the period itself.

Run `python -m unittest test_giant_activation`. The tests trace every
mark for all words of length through five on 0,...,4 and longer
samples. Through k=8 the exact T_k are 1,3,6,9,13,18,23,29 and the
equality maxima agree with an independent forward schedule search.
