# Pairing and first returns with a right wall

Here is a direct proof of the even reduction in [the position
rule](fuss-sweep.md), followed by an exact recursion at **any**
mass. Both extend to finite right walls.

Write F(k,b) for the position rule with all w_j<=b and final
right neighbor b, keeping w_0=0 and w_j<=kj. The inverse there
still applies with w_m=b. In particular this is a permutation.
At k=1 it scans ordinary forward gates in descending order on
sites 0,...,b. A pile at b cannot send its last particle to b+1,
exactly the effect of this final neighbor.

## A two-step identity

Let D x repeat each entry twice. With x_m=b define E x by replacing
each x_i by the two entries

    x_i,  x_i + [x_(i+1)>x_i].

On the whole k=2 position domain with wall b,

    F(1,b) D x = E x,         F(1,b) E x = D F(2,b) x.               (1)

Indeed at the first particle of a pair in D x, a gap greater than
one gives x_i immediately. A gap of one makes it copy the preceding
output, also x_i since that pair's second particle advanced. A
gap of zero propagates the same value. The second particle splits
off to x_i+1 exactly when there is room on the right, giving E.

At the first particle of the pair in E x the incoming gap is now
max(0,d-1) for d=x_i-x_(i-1). The test against its right neighbor
is still the equality of x_i and x_(i+1). These are the tests for
F(2,b). Every second particle copies, either by a unit gap or by
equality to its right. This proves (1).

For b>0 the D and E images are disjoint. At least one pair in E
splits since x_0=0<b. Thus every D cycle has exactly twice the
period of its smaller cycle. At mass 2m take b=2m-1. Only E can
reach this wall, and does so exactly when x_(m-1)=2m-2. This
recovers the period and terminal parity of the canonical counter
without any auxiliary marks, diagonal reconstruction or phase test.

## Restricting the ordinary sweep to a final tie

Now use k=1, put G_b=F(1,b), and let p(x) be the last position.
In size m+1 the states (x,p(x)) form the tie section. For a=p(x)
write C_a x for the first positive return of G_a to p=a starting
from x, in t_a(x) steps. This query is always defined by finiteness
and invertibility.

The first positive return to a tie under G_b has the following
form, omitting the duplicate position at both ends. The last column
counts visits to p=b in the half-open interval [start,end).

| Start | New prefix | Steps | Visits |
| --- | --- | --- | --- |
| a=b | G_b x | 1 | 1 |
| a<b | G_b C_a x | 1+t_a(x) | [a+1=b] t_a(x) |

For a=b both final particles copy together. Otherwise the extra
particle advances to a+1 and the prefix takes one G_a step.
Until the first return to p=a the prefix is strictly below a
and thus keeps taking G_a steps. The extra particle, at distance
at least two, stays at a+1. At the return it is just one ahead,
so the next step takes the prefix through G_b and makes a tie.
This proves all entries of the table.

Equivalently the section permutation is G_b following the disjoint
product of C_a over a<b, extending by the identity at a=b.
The cycles missing the section are exactly the extensions by a
constant r<=b of a smaller cycle with maximum p<=r-2. Indeed
without ties the last particle cannot move, and a unit gap would
force the next tie. The packed cycle always meets the section.

A wall query can itself be evaluated recursively with decreasing
particle count. Take one G_b step when starting at the wall.
From below, write the state as (x,r), r<b.

* If p(x)=r and r+1<b, use C_r on x, placing the extra particle at
  r+1 after t_r(x) steps. The skipped positions are strictly below b.
* If p(x)<r-1, run just x up to its first touch of r-1 with wall r-1.
  During this time the last particle stays at r and the lower wall
  cannot affect the prefix before the hit. That hit must exist on
  a trajectory known to reach b.
* After either skip, or directly in the remaining cases, take one
  ordinary step. In particular at a tie with r=b-1, this step
  already hits b even if C_r would take much longer.

Repeat until b is reached. The [counter](wall_returns.py) iterates
the table from the packed root and uses these recursive wall queries.
Its waiting times, combined with one step per section call, sum to
the literal period. At even canonical width (1) actually makes
every t_a equal to one, so even free wall queries would still
require p_n/2 section iterations there. A further method for
combining section steps is needed for an asymptotic improvement.

Run `python -m unittest test_wall_returns`. Checks include all
duplicates through seven smaller particles at every wall up to
2m, all tie returns through eight prefix particles, all packed
periods at walls 0,...,m-1 for 2<=m<=13, and reference canonical
counts through width 34.
