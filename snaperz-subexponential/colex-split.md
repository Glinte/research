# Exact product formulas when a correction is omitted

A sweep is the [increment](colex-sweep.md) D followed by corrections
N_1,...,N_(n-1). Omission below always refers to a correction N_i.
The increment can still act at i. The initial state is O_n.

Here are two formulas for modified sweeps. Write p_m for the actual
ordinary period, v_m for visits to terminal one and C_j for the
Catalan number.

* Keep only N_1,...,N_(m-1) at n>=m. If m is even and m>=4
  the resulting period is **p_m C_(n-m+1)**. Section 1 covers
  all m by wall counts.
* At width qm omit precisely the multiples of m. If m is even
  and m>=4, or more generally if m>=3 and O_(m-2)||(2,0)
  is off the ordinary root cycle, the exact period and terminal
  count for q>=2 are

      2^(q-1) p_m,       2^(q-2) v_m.                      (1)

Thus exponentially long periods really occur in the
[separated-rank counter](colex-carries.md). The formulas do not
assume exponential growth of the ordinary periods, nor do they
show that the omitted corrections can be dropped in Snaperz.

The exclusion for even m>=4 follows from the [alternating
sectors](defect-front.md). With head one the state must have
aligned good pairs. Its final (2,0) fails that test.

## 1. Keeping the first m-1 corrections

Use the ordinary sweep of mass m confined to k cells, 1<=k<=m.
Let P_k be the period of

    e_k = 1^(k-1) || (m-k+1).

It belongs to the packed cycle. Starting packed, the first k-1
sweeps extend the positive run by one at each tick. Further
pushes feed the last pile until the first m-1 ticks give e_k.
Let d_k indicate whether the same cycle contains

    z_k = e_(k-1) || 0                  (2<=k<=m).

For n=m+d, d>0, the truncated period is

    C_(d+1) P_m
      + sum_(k=1)^(m-1) P_k d_(k+1)...d_m
          * h binom(2d-2+h,d-1)/(2d-2+h),    h=m+3-k.      (2)

The terminal count is the truncated period at width n-1 with
the same m. At n=m use the ordinary P_m. This is a uniform
exp(O(m)) poly(n) counter by enumerating the required wall
cycles. Even an empty correction word is included at m=1.
When d_m=0, (2) collapses to the first formula above.

### Proof by joining cycles at two distinguished states

Take a consecutive group of the colex list with a fixed suffix,
leaving a prefix of length k and mass t>=m+1. All retained
corrections preserve that group. They read no particle past
m+1, and the test for an earlier double occupancy is also inside
the prefix. Consider a traversal entering at its first word,
stopping when D would advance past the last word. On a closed
copy of the group this is exactly one lap at the first word,
since the corrections fix a prefix consisting of k-1 singletons
and one final pile. More generally one can cycle D locally in
each closed piece and then splice the cycles by directing the
last increment to the next piece, followed by its corrections.
A consecutive list of closed pieces contributes the sum of these
first laps to the through traversal.

For k>m+1 every sublist at fixed preceding mass s_(k-1) is
closed, so just concatenate their contributions. For k<=m+1
split the list in the order (1) of [the increment](colex-sweep.md).
The first group has s_(k-1)=k-1. Next come the groups with
s_(k-1)=t,...,m+1. Finally come the groups with
s_(k-1)=m,...,k, if any. At k=1 there is simply one state.

Remove the middle groups temporarily. On the outside groups,
particle m+1 is at site k-1. Dropping particles past m
identifies this list with the mass-m colex list on k sites
when k<=m, and on m sites with an extra final zero when k=m+1.
The corrections agree with those of the smaller system. The
right guard for moving particle m is exactly the wall k-1.
All earlier double tests agree since the extra particles are
at that wall. At k=m+1 the guard is far enough to permit
all width-m moves.

Indeed the increment and correction identity also holds for
mass m>=k. Use s_k=m throughout the same carry proof. The
remaining gates sweep the suffix after the first double.
Any move trying to advance a particle from the final site is
disallowed by the last guard. Thus cycling the outside groups
alone gives exactly the ordinary wall sweep, contributing P_k
or P_m respectively.

The middle groups are closed individually. Putting them back
inserts their through traversals precisely before the first
word of the final groups. For 2<=k<=m that word projects to
z_k and the corrections fix it. Hence this insertion belongs
to the through traversal if and only if d_k=1. At k=m+1
there are no final groups, so insertion always occurs before
wrapping back to e_m.

Each contribution of the outside groups is indexed by the
positions of particles m+1 through n, the first being k-1.
The previous recursion visits such a group exactly when all
the indicated d_j at larger walls hold. Indeed the preceding
prefix length decreases by one per level, always taking a
middle group until reaching these outside groups. To count the
suffixes with first position b=k-1, subtract b from each of
the d-1 remaining positions. They form a weakly increasing list
u_i in [0,m-b+i] for 1<=i<=d-1. Its count is

    h binom(2d-2+h,d-1)/(2d-2+h),       h=m+2-b.

For example, the formula follows by splitting at u_1 and
subtracting u_1. With length l=d-1 the recurrence is
F(l,h)=sum_(j=2)^(h+1) F(l-1,j), F(0,h)=1. The displayed
binomial satisfies it by taking consecutive differences in h,
including value zero at h=0 for positive length. For b=m and
b=m-1 together the count is C_(d+1), since requiring the
first position at least m-1 gives exactly a width d+1 Catalan
word with an additional first particle at site m-1 and origin
shifted to that site. These two types both use P_m. This proves
(2). Finally the terminal-one initial interval is closed under
the corrections and gives the width n-1 traversal, proving the
visit count.

## 2. A single missing rank between arbitrary left and ordinary right

Take m>=3 and let L be D on m particles followed by an arbitrary
word of left corrections at ranks less than m. On width m+d,
d>=1, use the same word, skip N_m and then use N_(m+1)
through N_(m+d-1). Embed x in C_m and y in C_(d+1) by

    J(x,y) = x[:-1] || (x_last + y_0 - 1) || y[1:].

This is a bijection onto the states where particle m+1 is at
least at site m-1. Read x by retaining the first m particles,
and y from one particle at m-1 and all the remaining particles,
using m-1 as its origin.

Put B=A_(d+1) H_1, the ordinary rank sweep with its first gate
removed. The next state is exactly

    J(Lx, A_(d+1) y)     if Lx=O_m,
    J(Lx, B y)           otherwise,                          (3)

with just the following exception

    x=(2)||1^(m-3)||(0,1),     y_0>1.                        (4)

In (4) particle m+1 goes to site m-2 and leaves the image of J.

To check the increment, the first m-1 digits are the digits
of x. The further digits are those of y with m-1 added to their
masses. A full carry through the first m-1 digits resets x to
O_m and performs D on y. The only other dependence of the initial
digits on the right is a pull from digit m at digit m-1.
To reach this pull all previous digits must be last in their
order and s_(m-1)=m-1, precisely the displayed x. When y_0>1
the resulting s_(m-1) exceeds m. The first double is at m-2
and corrections cannot undo that change.

In every other case the left corrections act independently, with
a right guard at least m-1, as in Section 1. When D has reset x,
the right corrections complete its increment on y since N_1 on
y would be trivial. If D has not reset x, a double occurs strictly
before site m-1. The right corrections are ordinary H gates on y
with just H_1 absent. Left corrections preserve the location of
the double. This proves (3). The exceptional x maps to z_m
under L since its left increment produces z_m and no subsequent
correction can act there. Thus if z_m is absent from the left
cycle, (4) never occurs.

## 3. Doubling the left period

Assume z_m is absent and let P be the O_m period of L. The
first return to x=O_m always takes P ticks with right map

    A_(d+1) B^(P-1) = B H_1 B^(P-1).                         (5)

Suppose p_d divides P. Then the right orbit from O_(d+1)
under (5) has period exactly two. This yields total period
2P and terminal count (P/p_d) v_d.

For a proof write W(u) for the prime obtained by increasing
the initial cell of u by one and appending zero. The [first
prime identity](sortable-sweep.md#2-two-decompositions-at-the-maximum)
gives

    B(1||u)=1||A_d u,       B W(u)=W(A_d u).

Just before the exceptional H_1 in (5) the state is
1||I_d O_d. Since I_d O_d=(2)||1^(d-2)||0 for d>=2,
that H_1 gives W(O_d). At d=1 the same switch is (1,1)
to (2,0). After completing the B step the section state is
W(A_d O_d). Its next P-1 B steps return it to W(O_d),
so H_1 reverses the switch and B gives O_(d+1). Only the
first P phases can be terminal, exactly as claimed.

The enlarged orbit itself avoids z_(m+d) when d>=2. Such a
state would require x=O_m and y=1^(d-1)||(2,0). Its right word
is neither all ones nor a prime, excluding both section states.
Starting with one width-m block, append a width-m block at a
time. Divisibility persists since the period doubles. This proves
(1) by induction and works for any successive block lengths d>=2
with p_d dividing the accumulated period.

## Checks

Run `python -m unittest test_colex_split test_colex_carries`.
The [formula implementation](colex_split.py) is checked against
the independent carry counter for every cutoff through width 16.
The two-factor step is checked on full products including its
exceptional branch. Repeated blocks include widths through 85,
with separate checks for blocks of four through total width 160.
