# Native reflection centres form paths of particle pairs

Write K_m=D_m A_m^(m-1) for the reflection preserving the site of
the last particle. There is a direct **quadratic arithmetic**
recursion for the number of native K_m-fixed rows by last site.
It constructs the rows from paths whose steps record the actual
last sites of smaller projections at their own reflection times.
Combining it with [the sector counts](cut-time-native-fixed.md)
gives a polynomial count of the possible fixed crossing endpoints
of the [half-lap path](cut-time-pair-path.md) at **every even cut**.

At least ceil((n/2-2)/6) distinct even cuts of the packed even
orbit have such a fixed crossing at the far end of the path. This
does not identify the corresponding vertex or the time to reach it.

## Two types, one recurrence

Use even m and zero-based sites. Count K_m-fixed Catalan rows of
last occupied site r in two classes.

* N_m(r) counts native rows. The last site is a right member of a
  good pair or the unpaired head.
* T_m(r) counts rows whose sites before r obey the sector test
  with **r a left site**, and whose last pile is positive even.
  Call this the defect type. Here r<=m-2. At r=0 the same packed
  row can occur with either type, with different alignments.

Start with N_2(0)=N_2(1)=T_2(0)=1 and take missing values as
zero. For m>=4 use

    T_m(r) = sum_(p=r,r-2,...) N_(m-2)(p),          0 <= r <= m-2,
    N_m(r) = T_(m-2)(r) +
             (2-[r=m-1]) sum_(p=r-3,r-5,...) N_(m-2)(p),
                                                   0 <= r <= m-1.   (1)

Each sum stops before negative positions. Taking prefix sums of
each parity gives O(n²) operations through width n with O(n)-bit
integers.

### Proof by adding two particles

Given a target w of width m, put v=A w and let u be the first
m-2 particles of v in width m-2, with last site p. Since
A K_m A^(-1)=D_m A_m^(m-3), the [shared-particle reflection](peak-gap-reflect.md)
requires K_(m-2) u=u. The auxiliary word formed by a dummy at p
and the two extra particles must be fixed by D. The two conditions
are sufficient as well.

For this three-particle word there are only two possibilities.
One extra at p requires the other at p+1. With neither at p,
both must be at least p+2 and may be placed arbitrarily subject
to the suffix bounds. Indeed the D-fixed head equals the length
of the initial positive run. A head three is impossible with
mass three, and (2,1) padded by zeros is fixed. With head one use
D(1,0,z)=(1,0,A D z). The two-particle word z is fixed by AD
whether its particles coincide, are adjacent, or have a wider
gap. This follows directly by retiming the second particle one
inverse step.

The full list of transitions is below. Build v by appending two
zero cells to u, adding the two particles at the indicated sites,
then return w=A^(-1) v.

| Source u | Target w | Allowed r | Extra sites in v |
|---|---|---|---|
| N | T | r>=p, r-p even, r<=m-2 | r,r+1 |
| T | N | r=p | r,r+1 |
| N | N | r-p odd and >=3 | r-1,r-1 |
| N | N | r-p odd and >=3, r<=m-2 | r,r+1 |

For a native target, v is also native. If the extras are at
p,p+1 then p is a left site of a good pair, leaving u of defect
type. Otherwise u is native. The extras must form a double pile
at a right site at even distance at least two from p, or an adjacent
pair starting at a left site at odd distance at least three. In
the inverse sweep the double splits and the pair merges, giving
exactly the last sites in the table. These placements all yield
the required native v and have the D-fixed auxiliary word.

For a defect target the sweep of w reaches r with an even carry
at r-1 by [good-pair propagation](defect-front.md). If r=0 use
zero carry. The even last pile therefore receives either zero or
one unit and sends one unit to r+1. After removing the two extras
at r,r+1 the projected row u is native. With positive carry the
new pair at r-1,r is odd,odd and with zero carry it is zero,even.
At r=0 the remaining head is even. Thus p<=r with r-p even.
Conversely the inverse sweep on the appended row merges the
singleton at r+1. When r=p and u_(r-1)>0 it then transfers one
unit from r to r-1, leaving the even amount u_r+1. With no
positive predecessor it leaves u_r+2 at r. Sites before r agree
with the inverse sweep on u padded by zeros. This yields exactly
the defect type and proves (1).

## A restriction on actual centres

For any native K_n-fixed w put

    x_i=A^((n-i)/2) w,      y_i=P_i x_i,      i=2,4,...,n,

where P_i keeps the first i particles. Then y_i is the state at
level i in (1). Indeed retaining the first i-2 particles after
one sweep is unaffected by removing ranks after i, by
[particle causality](controlled-peak-recursion.md). Each x_i is
fixed by C_i=D_n A_n^(i-1). The type of y_i is T precisely when
its final pile is at a left site in x_i, including the alignment
choice at site zero.

On the packed lap take w=A^(p_n/2) R_n. This is K_n-fixed by
root symmetry. At a T cut the even particle cannot move by the
sector parity. It also stayed on the preceding step by reflection.
Together these are the two J steps paired around x_i, since the
site is a left site there. Thus A x_i is a fixed crossing of the
half-lap path at rank i. It is the far endpoint since the two
centres differ by half the primitive period.

If there are d defect levels, at least n/2-1-2d transitions
are N to N. Each increases the last site by at least three and
all other increments are nonnegative. The total increase is at
most n-1, giving d>=(n/2-2)/6. At fixed sites and types the only
remaining choices in this path are the two alternatives at some
N to N steps.

## Arbitrary shared ranks

For a native row of width n fixed by C_m, let e count the
particles after rank m at its site r. Write j=(n-m)/2 and
delta=m-1-r. With e even the lower prefix has type N. With e odd
it has type T. Indeed the total mass through a right site is even
and through a positive left site is odd. The sector is determined
by s=(delta+e) mod 2.

For j>0 multiply the appropriate lower count at r by

    W_1(delta-1+2e, j-e),                                     (2)

zero if either argument is negative. This is the exact number
of right completions. Apply the [D-fixed head formula](cut-time-native-fixed.md#removing-the-head)
to the shared auxiliary word with head 1+e. Its tail is aligned
for type N, or odd-headed with aligned remainder for T. In both
cases the remaining AD-fixed word must be staggered. Its width
is 2j+delta-1 and mass 2(j-e), giving (2). For j=0 the only case
is type N with e=0 and the right completion is unique.

Finally let m<n and consider fixed **crossing vertices** after
the pair at m. With lower last site r and excess e the count is

    T_m(r) W_1(m-r+2e, (n-m)/2-e-1),       e even, 0<=e<(n-m)/2.

Indeed by the [crossing product formula](cut-time-pair-path.md#two-involutions)
the lower core must be native K_(m-2)-fixed at a site p<=r
of the same parity. This gives exactly the first line of (1),
also valid at m=2 with the empty core. The two swapped integers
both equal e. The residual triangle is staggered, AD-fixed of
width n-r-2 and mass n-m-2e-2. These parameters give the second
factor. The [code](cut_time_fixed_heights.py) constructs any
indexed crossing by these independent choices.

Run `python -m unittest test_cut_time_fixed_heights`. Tests check
the native and defect sets, compare every cut histogram and every
fixed crossing against direct sweeps through width twelve, and
compare the last-position sums with the independent matched
injection recursion through width 128.
