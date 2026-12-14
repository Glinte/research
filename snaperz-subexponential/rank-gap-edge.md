# Moving a first cover away from an edge

Consider one group counted by G in the
[first occurrence forest](rank-gap-forest.md#a-test-with-one-group-and-one-binary-tree).
A large group whose cut lies near either edge has two possible
explanations. There is a comparably large group at an interior
cut, or many full covers survive **on a common smaller rank
range after deleting the closing frame**. In the second case
their histories there are disjoint even as sets of normalized
rows. This yields a smaller-width version of G on isolated
cycles, with a cost for the number of cycles encountered.

At the very first cut only the interior alternative is needed.
At the very last cut the smaller range, if needed, loses exactly
one particle and all its projected histories end just before a
first rise to the **same height**.

## Statement

Fix a rectangle of w consecutive ranks with both exterior cuts
free throughout its time interval, on the ordinary packed lap.
Number these ranks locally from 1 through w. Use a group of g
first marks of exactly this range with witnesses in the rectangle.
They have the same supplying cut c, absolute site of rank c at
the event and dyadic duration scale. Use either the general
forest or its prefix version throughout.

Take \(d\ge1,\ w\ge2d+2\). Call cuts \(d<i<w-d\) interior.
Assume c is outside the interior. Let I be the maximum size of
a group as above at an interior cut in this same rectangle,
allowing other sites and scales. There is a collection of P
projected histories described below, possibly empty, such that
\[
                  g\le 1+2n^3 I+4\cdot64^d P.              \tag{1}
\]
The right side uses the ambient width n. For \(w<2d+2\)
one can simply count the at most \(4^w\) different rows.

Each of the P projections uses the **same** proper central
range \(l+1,\ldots,k\) of width \(m=k-l\), where
\(0\le l\le d,\ 0\le w-k\le d\). On a witness \((s,t]\)
take the outputs \(s+1,\ldots,t-1\). On these outputs

* both exteriors of the central range stay free and every
  internal cut meets at least once,
* the two omitted strips have fixed normalized last rows,
  common across projections. Their isolated histories agree
  back from this frame for the length of the shorter history
  in each comparison,
* no normalized row of the central range belongs to two of
  the P histories.

In particular each projection supplies a different full-range
[merge endpoint](rank-merge.md) at the smaller width, by
stopping at first coverage. When \(l=0\) these endpoints are
prefixes if the original marks are. When \(l>0\) the shorter
range need not start at the head.

Let V count the different isolated m-particle cycles on these
P histories. Every such cycle is connected. Let \(G_{\rm cyc}\)
be the largest full-width group on one of these cycles, using
one period with any choice of seam. Take the previous contact
on the cycle, require the entire witness in the chosen period,
and use the same cut, site and scale within the group. Every
full-width mark is a first occurrence there since a row occurs
only once per period. Then
\[
                         P\le 2m^3 V G_{\rm cyc}.            \tag{2}
\]
For \(P=0\) omit this term. Thus for \(d=o(n)\), exponential g
and subexponential I force either exponentially many different
smaller cycles or an exponentially large group on a smaller
cycle. This leaves the number of cycles and their individual
group sizes open.

The projected histories occur in **different free intervals**
of the smaller range on the packed lap. In fact at least one
new exterior closes at each t, separating the projection there
from every subsequent one. Consequently (2) uses the isolated
cycle, and does not give a single smaller packed rectangle
containing these covers.

## Changing the supplying cut without losing firstness

Skip the earliest member of the group. For each later member
on \((s,t]\), call a cut late if its only contact on the witness
is at t. This includes c. Every late cut i gives a first mark
**at the same t and on the same range** with duration at least
\(t-s\).

Indeed the previous i-contact r satisfies \(r\le s\). There
was an i-contact in the earliest member's witness, disjoint
from the current one since both use c. Hence \((r,t]\) is
inside the rectangle. All internal cuts meet there and the
exteriors stay free. A copy of the i-mark recovers the whole
history back through the input at r by
[isolated reversal](rank-gap-descent.md#a-closing-row-recovers-the-preceding-gap).
It therefore recovers the c-mark at the very same output,
including the preceding c-contact at s. If the i-mark had
occurred earlier, so would the c-mark. On a time tie the
same displacement of the cut preserves the smaller absolute
cut. This proves firstness even when a competing copy occurs
at a different rank or site. For the prefix version compare
only prefix copies.

If an interior cut is late choose one and charge that mark.
There are fewer than n cuts, at most n sites and at most
\(2n\) scales. Each resulting group costs at most I. For
duration one **every** interior cut works, so just \(2n^2 I\)
suffices for those members. In particular at \(c=1\) one has
\(g\le 1+2n^2 I\). Indeed rank two stays within one of rank
one on every witness output, by the
[maximum argument](mass-kernel-rank.md#two-simultaneous-maxima),
so a late first cut forces duration one.

## Deleting the last frame

Now there are no late interior cuts and the duration is at
least two. Let l be the greatest late cut among the first d
cuts, or zero. Let k be the least late cut among the last d
cuts, or w. At least one of these two boundaries is internal
to the original rectangle. Every internal cut of the central
range meets before t. The two boundaries stay free until t.

At every late cut j write q for the fixed position of rank
\(j+1\) before t. The positions of ranks j and \(j+1\) are
\[
               (q-2,q)\text{ at }t-1,\qquad
               (q-1,q-1)\text{ at }t .
\]
This follows from the rank gate and unit speed at the first
hit. Thus at \(t-1\) the two dropped strips and central row,
each normalized separately, reassemble uniquely by inserting
gaps of two at the dropped boundaries. One isolated sweep
recovers the original mark. In particular, fixing the dropped
strips makes the last central rows pairwise different.

The normalized strip rows at \(t-1\) are Catalan. In fact for
each strip its first particle attains its maximum there, since
it stays fixed until that frame and either stays or drops at t.
On the whole witness all internal cuts of the strip have met.
The maximum of each next particle is at most one above the
preceding maximum. This holds at contacts and before the first
contact by the first-hit formula above. After a contact the
particle cannot rise on a free output. Applying this bound outward in
rank gives the claim. On the shortened witness each strip
evolves autonomously so its final row fixes its preceding
history. The lengths and two normalized strip rows cost at most
\[
          \left(\sum_{j=0}^d\operatorname{Cat}(j)\right)^2
                  \le 2\cdot16^d
\]
choices. Retain the largest class.

### A strip was dropped on the left

Suppose \(l>0\). The first l particles evolve autonomously
through t, including the unblocked advance of rank l to its
new maximum. Their distinct normalized rows on the witness
give \(t-s\le\operatorname{Cat}(l)\), by the
[closing bound](rank-prefix-duration.md#a-short-block-at-a-closing-cut).
In particular this case is impossible for \(l=1\).

If two central histories share a row, their final rows lie on
the same isolated orbit at signed distance at most
\(\operatorname{Cat}(l)-2\), by running forward from the
shared row. Since the final rows are different, retaining
one history and discarding all those intersecting it removes
at most \(2\operatorname{Cat}(l)-3\) histories including the
retained one. Greedy selection therefore loses at most
\(2\cdot4^d\).

### Only a right strip was dropped

Suppose \(l=0\). The central range is the first k particles.
Here no bound on duration and **no further loss** are needed.
Write \(z=P_k(t)\) in absolute sites. This height is common
to the class. Indeed \(c\ge k\). If \(c=k\) the site of c
is already given. Otherwise take the common normalized right
strip at \(t-1\) and sweep it with a left neighbor at site
\(-1\), in coordinates relative to the strip's first position
at \(t-1\). That position was \(z+1\). The resulting position
of rank c relative to \(z+1\) and its given absolute site
recover z.

The first particle of the rectangle has fixed site \(p_0\).
Each central history lies strictly below last position \(z-p_0\)
in normalized coordinates. Its next isolated output first
hits that height and is the actual prefix at t. A shared row
would give the same hitting row and hence the same preceding
row by inversion. This contradicts distinct final central
rows. The same first-hit argument rules out repetitions within
each central history. Thus if the group's lower duration
threshold is L,
\[
           P(L-1)\le
              \min\left(\operatorname{Cat}(k),
                     \binom{k+z-p_0-2}{k-1}\right).
\]
The binomial counts ordered rows with first position zero and
remaining positions strictly below \(z-p_0\).

For \(d=1,\ c=w-1\), every uncharged witness of duration
at least two is of this kind. Its dropped strip is the single
last rank. One may therefore replace \(4\cdot64^d P\) by P
in (1) in this case, and \(m=w-1\).

## Passing to an isolated cycle

The two cases prove (1). For (2), put each remaining central
history on its isolated cycle, using its initial normalized
row. Stop at the first coverage within the history. Some cut
is first contacted on that output, so extending back to its
preceding cyclic contact gives a full-width mark. Even if the
history traverses a period, first coverage takes at most one
period. Disjointness in rows gives distinct marks on each
cycle. Group them by cut, site and scale, with at most
\(2m^3\) possible labels. The witnesses of one such group
are disjoint cyclic intervals since the cut is common.
Placing the seam just after any contact at this cut preserves
every whole witness. This proves (2).

## Finite checks

The [scanner](rank_gap_edge.py) uses the first forest. It skips
the first member, verifies the alternative first marks at all
late interior cuts, groups the other projections by the two
strip rows and packs their central histories greedily.
At each n and d it reports the group with most uncharged
members after the skip.

    python3 rank_gap_edge.py 19 25 31 35 50 --edges 1 2 4
    python3 -m unittest rank_gap_edge_tests

Examples below give the absolute rank range and the **local**
supplying cut. Each selected example retains every member
after the initial skip. The last column gives isolated periods
with numbers of projected histories in parentheses, using
the scanner's optional cycles function.

| n | d | Range | Cut | g | m | Periods and counts |
|---:|---:|:---|---:|---:|---:|:---|
| 19 | 4 | 1–16 | 4 | 8 | 12 | 30 (2), 42 (1), 44 (1), 56 (2), 106 (1) |
| 31 | 1 | 17–28 | 11 | 9 | 11 | 33 (3), 66 (5) |
| 35 | 1 | 17–30 | 13 | 15 | 13 | 208 (4), 348 (10) |

The [tests](rank_gap_edge_tests.py) also compare the projected
rows with direct packed trajectories through width 20, including
examples dropping both strips. These are finite observations.
