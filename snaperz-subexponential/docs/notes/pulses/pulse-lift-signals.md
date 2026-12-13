# The controlled distance and the erasure clock in one support history

A single ordinary forward trajectory measures two clocks. For the
first, use [controlled distance](pulse-lift-reverse.md) in the rank
sweep. For the second, take [reverse erasure age](../../../reverse-erasure.md)
in the ordinary site sweep. At every ordinary time, record just the
head occupancy and the set of occupied sites.

* Propagating time labels through these supports gives the first
  clock in rank time. An ordinary step contributes zero, one or two
  successive rank ticks according to the motion of the rightmost site.
* Sampling this clock only at terminal visits gives the second one.
  Thus each positive ordinary erasure marginal is an exact sum of
  positive controlled increments, with a known grouping.
* At width n>=17 **every** label of the first clock is the ordinary
  time of a sixteen-one prefix. Its positive increments are at least
  467, including those between terminal visits.

The [algorithm](../../../pulse_lift_signals.py) needs O(n) label storage to
stream both clocks. Its input still spans a complete physical
blockless period. The last bound is a constant-factor restriction on
the number of increments.

## 1. Ages at every site, including unbalanced cuts

Let A be the increasing forward gate sweep, B the decreasing forward
gate sweep, and C the inverse of B. Use occupancies on sites 0,...,n-1.
On the canonical trajectories put

    X_s = A^s R_n,           x_t = B^t R_n,

for the packed root R_n and arbitrary integer times. The particle
positions of x_t follow the unit-threshold rank sweep F. Write p(t)
for their last position and h(s) for the rightmost occupied site of X_s.

Define W on nonempty prefixes with positive head by these rules.

* At width one, W((a))=1-a.
* Otherwise delete a positive final site for free.
* At a zero final site, apply the inverse of A and charge one tick.

An infinite wait gives infinite W. On a balanced prefix, W is the
usual reverse age w, since positive final occupancies there are one.
At widths i from 1 to n put

    beta_i(s) = s-W(X_s[:i]).

The inverse boundary gate at a cut ending in zero is inert. Therefore

    beta_1(s) = s+X_s[0]-1,
    beta_i(s) = beta_(i-1)(s)      if X_s[i-1]>0,    i>=2,
              = beta_i(s-1)        otherwise.                 (1)

This extends the [balanced-cut rule](../../../prefix-ages.md). Each site is
periodically positive since X visits the all-one word. Hence all
labels are finite. The head label is nondecreasing because the head
loses at most one unit per step. In fact it is the next time at or
after s when the head equals one. Each successive label in (1) is
its left neighbor sampled at the last positive visit of the site.
Thus labels are nondecreasing in time and nonincreasing in i.

For the other schedule let D sweep C and delete a positive final site.
Use the [packet statistic](pulse-lift-packets.md) V equal to D lifetime
less the mass of its final packet. Write

    a_i(t) = t-V(x_t[:i]).

Again these labels are finite. For example B sends the all-one word
to the packed root, so every site is periodically positive. One has

    a_1(t) = t+x_t[0]-1,
    a_i(t+1) = a_(i-1)(t)          if x_t[i-1]>0,    i>=2,
             = a_i(t)              otherwise.                 (2)

Indeed D on the i-prefix of x_(t+1) returns exactly the (i-1)-prefix
of x_t in the positive case and its i-prefix otherwise, by packet
coupling. At i>=2 the last packet is still ahead and V includes the
cost of this sweep. Recursion gives finiteness starting at i=1.

Consequently the distance contributions at levels 2<=i<=p(t) of
[the packet formula](pulse-lift-packets.md#2-every-level-of-the-shortest-controlled-path)
are the nonnegative differences a_(i-1)(t)-a_i(t). These differences
continue to be defined through i=n. In (2) a difference moves one
level to the right if its corresponding site i-1 is occupied, and
waits otherwise. Contributions arriving at the same level add.
New differences enter at level two from increments of a_1.

## 2. The exact change of time

Let S_j denote cumulative mass through site j, with S_(-1)=0. The
[tail triangle](pulse-lift-packets.md#4-converting-a-general-first-hit-to-one-packet)
intertwines B with A and fixes R_n. Its cumulative mass through site
j is the cumulative mass there after j steps of B, since its last
gate at the cut is occurrence j. Hence

    S_j(x_t) = S_j(X_(t-j)).

In particular x_t[j] equals the carry at site j immediately before
its own gate in the A step from t-j to t-j+1. Subtract the formula
at j-1 to see this. The gate preserves positivity at its own left
site, and at j=n-1 the carry already gives the final output. Thus

    [x_t[j]>0] = [X_(t-j+1)[j]>0].

Comparing (1) with (2) gives the identity

    a_i(s+i-1) = beta_i(s).                                    (3)

The head agrees directly. At each subsequent site, periodic positive
visits force equality by induction. This relates the two erasures
also at prefixes of positive excess.

Write g for distance from the packed position word by any sequence
of F and its clamped version H. Define the shifted clock

    b(t) = t+n-1-g(x_t),

where g is evaluated on particle positions. It is nondecreasing by
the one-step distance bound and gains one full period per lap.
For each ordinary step s-1 to s put h=h(s-1) and r=h(s). Then

    for each i=h,...,r,   t=s+i-1,   p(t)=i,   b(t)=beta_(r+1)(s).  (4)

Indeed the cumulative relation at i says p(t)<=i exactly when h<=i,
and at i-1 says p(t)>=i exactly when i<=r. The ordinary rightmost
site can rise or fall by at most one. A positive left cell stays
positive after its gate, a rightmost unit can move left by only one,
and a carry into trailing zeros can advance by only one site.
The lists of t in (4) therefore partition rank time in order.

For i>0 the [packet distance identity](pulse-lift-packets.md)
gives g(x_t)=n-1+V(x_t[:i]), so b(t)=a_i(t)=beta_i(s).
All sites i,...,r of the new row are occupied, including site h
when the right edge rises. Thus beta_i(s)=beta_(r+1)(s). At i=0,
X_(s-1) is packed, x_t is packed too, and beta_(r+1)(s)=s+n-2
for n>=2, as required.

In particular, beginning at the packed root s=0 one may initialize
all but the head labels as unknown. Each step of the initial ramp
sets every label through its rightmost occupied site, and at s=n-1
all labels are known. With period P, steps s=1,...,P emit exactly
the rank times t=0,...,P-1.

## 3. Grouping by terminal visits

Each terminal visit X_s[n-1]=1 corresponds to t=s+n-2 with
p(t)=n-1, and conversely. There (4) gives

    b(s+n-2) = beta_n(s) = s-w(X_s).

Between such visits beta_n is constant by (1). For consecutive visits
v<s use the [reflected lift identity](../../../clock-lift-dual.md#3-which-part-of-the-positive-support-is-visited)
with the contact reflection K. The erasure marginal at K X_s is

    1+H_G(A K X_s)-H_G(K X_s)
        = beta_n(s)-beta_n(s-1)
        = b(s+n-2)-b(v+n-2),                                  (5)

where H_G is the ordinary forward erasure lifetime. The marginal
vanishes on all other steps. Thus sampling b at terminal visits
coarsens its increments exactly. Both lists of positive increments
sum to P.

## 4. Every emitted label is a section time

Assume n>=17. Use the [sixteen-cell suspension](../../../section-prefix-recognizer.md)
on the canonical cycle and call an ordinary time with prefix O_16
a section time. Consecutive sections are separated by 466+c steps,
c>=1. Between them there are 436 autonomous rows beginning at O_16,
then 30 response rows F_j(c), 0<=j<30, and c drain rows having
prefix (a,1^15) with a=c+1,...,2.

Every beta_17 is a section time. In the autonomous rows beta_16
holds the section time, since site 15 is zero except at O_16.
In the response rows site 16 is zero so beta_17 does not change.
In the drain rows beta_16 equals the next section time by (1).
This covers every assignment to beta_17. All labels farther right
inherit this property, proving the claim in (4) for r>=16.

Now suppose h<=r<16. Both rows are supported entirely in the first
sixteen sites. The previous row cannot be autonomous by mass. From
a drain row all sixteen sites stay positive, so (1) gives the next
section time. From a response row necessarily c=n-16. At response
index 15 the full word is R_n. Before this index within the response
the rightmost site falls on every step, precluding h<=r. Indeed
the u-th inverse sweep of R_n for 0<=u<=15 has rightmost site u
with occupancy n-u, by the inverse gate at its right edge.
At or after index 15 the initial expansion from R_n is positive
through the new rightmost site. Its head label is the next section
time. This proves the remaining cases.

Hence every positive increment of b, and every positive marginal
in (5), is a sum of complete section lengths. Both supports have
size at most floor(P/467).

## 5. Checks

The columns below count the positive increments before and after
grouping, with the respective minima. The table comes from
`weights(n)` in the reference implementation.

| n | P | Terminal visits | Controlled | Min | Grouped | Min |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 17 | 467 | 436 | 1 | 467 | 1 | 467 |
| 19 | 936 | 364 | 2 | 467 | 2 | 467 |
| 25 | 3753 | 1824 | 7 | 468 | 7 | 468 |
| 28 | 7520 | 78 | 16 | 468 | 2 | 478 |
| 31 | 115318 | 45826 | 125 | 467 | 45 | 467 |
| 34 | 8920 | 3492 | 3 | 1872 | 3 | 1872 |
| 35 | 201661 | 56320 | 106 | 467 | 32 | 467 |
| 42 | 185444 | 524 | 185 | 468 | 3 | 1872 |
| 50 | 439822 | 71672 | 50 | 468 | 3 | 2372 |

Run `python -m unittest pulse_lift_signals_tests`. Checks include
all prefixes of every Catalan word through width seven, independent
rank distances through width 19, reverse ages and the section bound.
