# When the extra particle splits at odd width

Use the [decreasing position sweep](fuss-sweep.md) F_1. It is
conjugate to the ordinary sweep preserving the packed root. At
even width the orbit from that root has a pairing into equal
positions every other step. At odd width one might try allowing
one extra particle, in a different place at each such step. This
works for an initial interval whose length can be found exactly.

**Theorem.** For odd n>=3 count double sweeps t from the first
F_1 step out of the packed root. Thus t=0 means phase 1 and
general t means phase 1+2t. Count sites with an odd number of
particles. The count is one up to, but excluding, the following
time, when it is three.

    t = n-1 + D/2 + r.

The table gives D, the number r of pairs released, and the three
odd sites, numbered from zero. Write y=n-1-2r.

| n | D | r | Odd sites |
|:---|---:|---:|:---|
| 3 mod 8 | 2 | 1 | y, y+1, y+2 |
| 5 mod 16 | 6 | 2 | y, y+1, y+2 |
| 13 mod 16 | 6 | 2 | y-8, y+1, y+2 |
| 7 mod 16 | 2 | 3 | y, y+1, y+2 |
| 15 mod 16 | 2 | 3 | y-8, y+1, y+2 |
| 9 mod 16 | 16 | 4 | y, y+1, y+2 |
| 1 mod 32 | 436 | 4 | y, y+1, y+2 |
| 17 | 436 | 8 | 0,1,2 |
| 17 mod 32 and n>=49 | 436 | 12 | y, y+1, y+2 |

Double sweeps continue across any return of the original orbit.
The formula takes O(log n) bit work. It describes these phases of
the decreasing scan. A fixed pairing of simultaneous positions
in the physical increasing scan is a different condition.

For **arbitrary** input with one odd pile we can find the first
split and its three positions from the pairs to its left and the
first right position alone. The work is quadratic in width plus
at most **one first passage query on a smaller F_2 system**. We
characterize infinite waits too. The [implementation](odd_pairs.py)
executes that query literally unless given a faster solver. The
root formula avoids it entirely. These results leave the later
interactions and the general period count open.

## 1. Three local cases

Write Dbl(w) for repeating each entry twice. A word with one
odd pile has a unique decomposition

    Dbl(w), y, Dbl(z),      last(w) <= y < first(z).

Put x=last(w), c=first(z), omitting comparisons involving
a missing value. Set h=y-x or infinity for an empty w. Let
v=F_2 w. For a suffix z, write F_2(z | a,b) with an extra
preceding position a in the input, replaced by b in the output.
Explicitly, read each position d with input predecessor a and
output predecessor b and emit

    d      if d-a>2,
    b      if d-a=2, or d-a<2 and the following input equals d,
    d+1    otherwise.

Use d and this output as the next two predecessors. Write v-
for v without its last entry.

* **Release**, h=0. Remove one pair from the left. The result is

      Dbl(v-), q, y+1, y+1, Dbl(F_2(z | y,y+1)).

  Take q=y if |w|=1 or the last gap in w exceeds two.
  Otherwise q=last(v-). In all cases q<=y.
* **Split**, h>0 and c=y+1. Write z as j copies of c followed
  by u with no further copies. Put q=last(v) for h=1,2 and q=y
  otherwise. The result is

      Dbl(v), 2j-1 copies of q, y+1, y+2, Dbl(F_2(u | y+1,y+2)).

  Exactly q,y+1,y+2 have odd multiplicity.
* **Separation**, all remaining cases. The result is

      Dbl(v), q, Dbl(F_2(z | y-1,y-1)),

  with q=y+1 if h=1, last(v) if h=2 and y otherwise.
  When z is nonempty its first position stays at c.

Here is a direct verification. On a doubled word a first sweep
sends every pair a,a to a,a+e where e indicates a strictly
larger following position or the end. On a second sweep the
pair is equal again, following the [duplication
identity](orbit-lift-diagonal.md). For consecutive distinct
pair values, the input gap to the first member in the second
sweep has been reduced by one. This explains the threshold two
and the virtual guard a=b-1 when the preceding entry of the
intermediate word is b. In the separation case c>=y+2 gives
a gap at least two in the intermediate word, so the first
entry simply retains c.

For h>0 the first sweep of the left pairs is unchanged by y.
The singleton itself stays at y. This includes h=1 because
it copies the advance of the preceding pair. The second sweep
then gives Dbl(v) on the left. If c>=y+2 or absent, the
intermediate gap from the preceding pair to y is h-1, giving
the separation rule. If c=y+1, the 2j-1 initial members of its
run copy y and the last advances to y+2. The second sweep thus
sees 2j copies of y followed by y+2. The first 2j-1 all give
q by the gap test, the last advances to y+1 and y+2 stays.
The first right pair after this run has the stated guard.

At h=0 the last left pair stays y,y on the first sweep while
the extra particle advances to y+1. The second sweep makes
the first member of this pair copy the preceding output at
gap at most two in w, and otherwise leaves it at y, including
the case with no predecessor. All earlier left pairs still
give Dbl(v-). The second member advances to y+1 and the extra
particle copies it. The first sweep starts the right pairs
normally even at c=y+1 since the preceding y advanced. In the
second sweep their preceding input and output are both y+1.
This verifies the remaining rule.

## 2. At most one long wait

An interval of separations at h=1 increases y each time, so
has length at most n. The last coordinate of F_2 increases by
at most one. At h>=3 both y and the first right position are
fixed until the first time last(w) reaches y-2 under F_2.
Use the one passage query there. If this never happens there
will be no split. At h=2 the next separation produces h=0.
A split has priority over separation throughout this argument.

Releases continue until |w|=1 or the last gap exceeds two.
Each removes a pair from the left and puts the first right pair
at y+1. On the final release the new singleton is still y but
now h>0, by the unit advance bound. Thus the next tick splits,
including when no left pair remains. This proves the claimed
independence and query bound.

In fact on the Catalan domain at n>=3 the only infinite case
has a permanent isolated singleton, with c>=y+2 or no right
pair, and last(w)<=y-3 throughout its F_2 cycle. Indeed a
permutation returning to its initial input could neither lose
left pairs nor strictly increase y during a lap of one-odd
words. Hence no release, h=2 or h=1 can occur. Empty w would
force the first right position to be one. Conversely these
conditions suffice by separation. The particle of rank 2|w|
never reaches its maximal position, even on the intermediate
steps, since y<=2|w|. The [contact
criterion](orbit-lift-diagonal.md) therefore excludes this
case on the erodible domain.

## 3. The first contact from the packed root

Write d=n-1=2m. Start with w all zero, y=1 and z empty.
The last coordinate of F_2^j w is j through j=d-2. For the
first m-1 steps (until reaching 0,1,...,m-1) this follows by
extending the increasing suffix one site left at a time.
The next m-1 steps follow from the same unit rises at the last
position as in the [root diagonal](orbit-lift-diagonal.md).
At t=d-1 the singleton has therefore reached y=d. It remains
there until a separation at h=2.

On the even system the ramp at t=m-1 equals the Y_2 code of
R_d. Subsequent F_2 steps are A_d² in this code, and a maximal
last position indicates that the next A_d step ends in one.
Thus t=d-2 tests the all-one configuration. Let D be the first
positive terminal return from O_d, as in the [all-width
calculation](unimodal-return-kernels.md). The next maximal
position occurs D/2 steps later. The h=2 separation gives first
contact at

    t_0 = d-1+D/2,       w = Y_2(A_d^(D+1) O_d).

There are r successive releases, then one split as claimed.

## 4. Certifying the table uniformly

At the jth release test, j from zero, the left word is the
first m-j entries of F_2^j w for w at t_0. Indeed every
release takes one F_2 step and discards the last entry.
In an F_2 step, each output needs only the prefix through
one further input. We therefore read the last gap of that
prefix. On a final gap greater than two the next full word
still separates its old last entry from the retained prefix.
This allows the same full-width computation for the singleton
test at the split, including its value q.

For 1<=b<=40 and 0<=j<=13, the number of entries of F_2^j w
in the last b sites equals

    half the mass of the last b sites in A_d^(D+2j+b) O_d.

Indeed the prefix sum through site i in C_d x is the sum
through i in A_d^(d-2-i) x by the diagonal identity. Take
i=d-b-1 and x=A_d^(D+1+2j) O_d. Only d>=144 is needed here.
Thus the last 40 sites through time 502 suffice if the gap
tests and the selected output are in this interval.

By the [all-one prefix calculation](all-one-projection.md)
these sites are identical at d and d+32, for every even d>=144.
Through tick 435 one can insert two independent initial
sixteen-cell blocks. At tick 435 write the larger state as
a prefix of six such evolved blocks, two additional blocks,
and the same suffix as in the smaller state. That suffix has
length at least 48. The next 67 sweeps on the two additional
blocks have equal entering and leaving carries, with the
prefix shrinking one site per step and the suffix growing by
one. Hence the required suffix agreement and the equality of D.

The function `certificate()` verifies the carries, D, the
release tests and all three sites at every even d from 2
through 174. For d>=144 it checks that each required position
is in the last 40 sites. This proves the reduction by 32.
Run `python -m unittest test_odd_pairs` for the certificate,
all one-odd words through n=11, and independent packed-root
tests including much larger widths.
