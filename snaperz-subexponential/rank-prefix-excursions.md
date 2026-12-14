# Disjoint excursions of autonomous prefixes

Two free intervals at the same cut can have different stationary right
positions yet repeat many of the same left rows. After identifying
equal rows on their **autonomous cycles**, the intervals are nested
or disjoint. Only the outermost ones are needed, across the entire lap.

For each cut \(2\le m<n\) take the maximal [gaps](rank-prefix-duration.md).
Keep a gap only if all cuts strictly before m had contact somewhere
during it. Read only the first m positions on each output. Among
these lists of rows erase duplicates and lists contained in longer
ones. Denote the retained lists by \(\mathcal D_m\). At \(m=n\)
use the single list of packed outputs 1 through p, including the root.

On each list mark greedily. Accumulate contacts starting on its first
row. When every internal cut has met, mark that row and clear the
accumulator. Write \(G_m\) for the total marks at m and
\(G=\sum_{m=2}^n G_m\).

**Theorem.** For the [first component](rank-prefix-reach.md), with
\(J_{0,m}\) counting just endpoints of width m,
\[
  G_m\le J_{0,m}\le \left\lfloor\frac{m+1}{2}\right\rfloor G_m,
  \qquad C_0(k)\le k G .
\]
Moreover
\[
  G\le(n-1)\sum_{k=1,2,4,\ldots\le p} C_0(4k)/k .
\]
Thus G can replace \(J_0\) up to a polynomial, and is a direct upper
bound on P in the [period estimate](rank-prefix-duration.md).
G counts the maximum number of prefix covers using disjoint **sets
of projected rows**, even if they occur at different places in time.
Equivalently it is the fewest projected rows needed to hit every such
cover. The growth of G on the packed orbits is open.

## Why entire lists can be erased

During a maximal gap at cut m let q be the position of particle
\(m+1\). It stays fixed. The previous output had contact with that
particle, so the m-th position was \(q-1\) and drops to \(q-2\)
on the first free output. Indeed a move of the right particle always
gives contact, and the left one has unit speed. It stays strictly
below \(q-1\) throughout the gap and reaches \(q-1\) at the close.
All these updates from the previous output through the close are
ordinary sweeps of the m-particle prefix. The last particle in the
prefix never sees a tie on the right on those inputs.

Consequently the list is a **whole excursion** of the isolated
last position strictly below \(q-1\). There is no repeated row on
that excursion, since it is part of a permutation cycle containing
the two threshold visits. If two lists share a row they lie on the
same cycle. For equal thresholds they agree. For unequal thresholds
the excursion below the smaller threshold is contained, in order,
in the one below the larger. There is no ambiguity about cutting
the cycle into a line since an occurrence of its maximum belongs to
neither excursion.

Every contact test at a cut below m uses just the row on the list.
Hence even a single copied row identifies the same point in the
longer history, and every window in the shorter list survives in the
longer one. The retained lists have pairwise disjoint sets of rows.
This proves the assertion also for the full-width list, where all
rows are distinct by first return.

## Packing and hitting

An interval of outputs forms a prefix cover of width m when the
right cut is free throughout, if present, and every internal cut
meets. Such an interval occurs in one retained list by the preceding
argument. Conversely every cover found on a list occurs physically.
At full width a cyclic window crossing the seam contains the root
and needs only that singleton cover.

The greedy covers are pairwise disjoint in projected rows. Every
cover contains at least one mark, since otherwise it is wholly
between successive marks or in an unmarked end, where its contacts
would have triggered another mark. This proves both optimality
statements. For \(C_0(k)\), a marked row and one of k possible offsets
determine the full window's final component row by the isolated sweep.

Every mark gives a distinct endpoint counted by \(J_{0,m}\). For
the other direction assign each distinct endpoint a witnessing cover
in its list and choose a mark in that cover. If the endpoint is
strictly later than the mark it has a cut first making contact at
that later endpoint. This must be a free cut at the mark and the
first contact since the mark at that cut. Thus each free cut
contributes at most one later endpoint. On a Catalan row the gaps
sum to at most \(m-1\), so at most \(\lfloor(m-1)/2\rfloor\) are free.

For the last inequality group the greedy covers by length in
\([k,2k)\). For a cover ending at t use the k cyclic windows of
length \(4k\) ending at \(t+r\), \(0\le r<k\). Each first component
includes the m-particle prefix since it contains the cover. Its final
row determines all earlier rows in the window by [isolated reversal](rank-window.md#what-one-row-specifies).
For fixed m read the first m positions at offset \(k-1\) **backwards**
from the last output. This is inside the cover for every r. The
disjointness in projected rows identifies the greedy cover, and the
position of this row inside it identifies r. Thus each m costs at most
\(C_0(4k)/k\) covers.

## Ignoring short covers in the period bound

For an integer \(U\ge1\), run the same greedy rule, now waiting
until at least U outputs have accumulated since the last reset
**and** all internal contacts have occurred. Let \(G(U)\) be the
new total. Keep the same lists. A list shorter than U contributes
zero, and one of length L contributes at most
\(\lfloor L/U\rfloor\) regardless of its short covers.

The packing and hitting arguments apply verbatim to covers of length
at least U within the lists. There are at most \(k-1\) starts of a
k-window crossing the seam between the last and first output. Hence
\[
  C_0(k)\le k G(U)+k-1\quad(k\ge U),\qquad
  G(U)\le (n-1)\sum_{k=U,2U,4U,\ldots\le p} C_0(4k)/k .
\]
The shift proof only uses disjointness and coverage. It still works
when the last necessary contact preceded the mark.

In particular the [period bound](rank-prefix-duration.md) at
threshold U allows \(P=1+G(U)\). This avoids a cost proportional
to U in the base raised to \(\lceil n/d\rceil\). Only the covers
column and its per-list maximum change with the scanner's
`--minimum` option. For example at \(U=32\) the totals at widths
19, 25, 31 and 35 are 17, 35, 684 and 1090.

## Restrictions on the autonomous cycles

For a proper retained list let R be the largest last-particle site on
its entire isolated cycle. At any output in the list by which all
internal contacts have occurred, truncate the occupancy row through
site R. Under inverse sweeps **site R is strictly last to activate**.
Indeed \(R\ge q-1\) by the close. In the covered window all sites up
to the observed maximum have been active by the
[activation identity](carry-return-activation.md#the-particle-and-site-ranges).
Continuing backwards through the previous occurrence of R, the last
particle must traverse every skipped height. This is the single
[block condition](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row)
when \(R=m-1\). For \(R<m-1\) the truncated row has excess mass, so
the activation assertion here uses the actual isolated m-particle
cycle with zero padding.

There is a further restriction from the **packed** start. At every
phase and every \(17\le m\le n\), clipping to the first m particles
and padding to m sites gives a row in the [sixteen-site suspension](section-prefix-recognizer.md).
This includes times outside the free intervals.

* An autonomous sixteen-site prefix has mass sixteen and survives
  clipping. In the response \(F_j(c)\), \(0\le j\le15\), the variable
  pile is the rightmost occupied site of the first sixteen at position
  \(15-j\), of size \(c+j+1\). The earlier mass is \(15-j\). These
  are entries of the [certified trace](sixteen_section.py). Clipping
  inside this prefix gives \(F_j(m-16)\), still followed by zero.
* In the later response and drain the prefix consists of a pile
  followed by consecutive singletons then zeros. If clipping removes
  any of those first sixteen particles' sites, the new prefix has
  \(a=m-r\) followed by r singletons with \(r<15\), then zeros.
  This is \(F_{15+r}(m-16)\). If clipping only changes the exterior,
  the required response zero or the unrestricted drain condition
  still holds.

In particular a free cut at \(m\ge17\) must have \(q\ge17\).
In the autonomous case the first sixteen sites contain only sixteen
particles. During the response no such free cut lies before the
variable pile or after it inside the occupied part, and site sixteen
is empty. In the drain the initial sixteen sites have no holes.

Thus one can use the [kernel multiplicity](rank-prefix-kernel.md)
on every proper retained list with \(m\ge17\). Each cover needs a
contact at cut sixteen. Between the end of one free run at sixteen
and the beginning of the next, there are at most
\(31+(m-16)=m+15\) consecutive contact outputs in the isolated
cycle. Every contact run intersecting the list except possibly the
first has its close inside, strictly below R. This gives
\[
  G_m\le |\mathcal D_m|(m+15)\big(1+B_{16}(m-16)\big)
                 \qquad(17\le m<n).
\]
Neither the number of retained lists nor the kernel bound is known
to grow subexponentially. The full packed list needs its own
cover count.

## Measurement

The [scanner](rank_prefix_excursions.py) reads a literal packed lap.
For each width it keeps just one active gap per first row. That row
determines q by adding two to its last position, hence determines
the whole gap. Scanning the remaining lists longest first, a first
row already seen means the entire list is redundant. To count the
distinct endpoints on each retained list, initialize all last
contact times to the time before its start and count strict increases
of their minimum. Such an increase is exactly first coverage from
some start on the list.

All columns pool widths including the full list. Raw counts only
gaps containing a cover. Largest is the most marks in any one
retained list.

| n | Raw | Distinct | Retained | G | Largest | \(J_0\) |
|---:|---:|---:|---:|---:|---:|---:|
| 19 | 282 | 24 | 18 | 147 | 45 | 160 |
| 25 | 1136 | 33 | 25 | 199 | 45 | 221 |
| 31 | 35368 | 519 | 458 | 1536 | 295 | 2059 |
| 35 | 61944 | 849 | 757 | 2249 | 270 | 3057 |
| 50 | 135129 | 1851 | 1572 | 4694 | 204 | 6362 |
| 69 | 346573 | 3833 | 3383 | 8906 | 204 | 12205 |

The [tests](rank_prefix_excursions_tests.py) check nesting against
explicit sets, endpoint counts against independent witness enumeration,
and the two restrictions on autonomous rows.

    python3 rank_prefix_excursions.py 19 25 31 35 50 69
    python3 -m unittest rank_prefix_excursions_tests
