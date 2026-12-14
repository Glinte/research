# Repeating the prefix construction inside a finite piece

The [leaf interval partition](rank-gap-tapes.md) leaves autonomous
pieces on its right. They need not begin or end packed. The same
partition can be repeated in those pieces with two small boundary
corrections. The count that matters is the set of prefix endpoints
**separately in each selected interval**, at each fixed depth.
There is no maximum over arbitrary start times or arbitrary gaps.

Start with the packed graph at depth zero. For each of its distinct
productive vertices take one copy of each nonsingleton right piece
as a child problem. Use the finite construction below on every
child problem and continue in the same way. Write \(F_i\) for the
largest number of distinct prefix endpoints in any one problem
at depth i after the shortening below. Count all witnesses, including
those skipped by pruning. Take at least one, also at empty levels.
Thus \(F_0=J_0\) in the [root notation](rank-gap-root.md).

**Theorem.** For \(n\ge2\) and every \(1\le k\le n\), the global
[merge count](rank-merge.md) satisfies
\[
  \max_i F_i \ \le\ J\ \le\
   (6k+1)n^2\,4^{n/k}\prod_{i=0}^{k-1} (3n^2 F_i).          \tag{1}
\]
In particular \(J=\exp(o(n))\) if and only if
\(F_i=\exp(o(n))\) for **each fixed** i. Indeed for any fixed k
the upper limit of \(\log(J)/n\) is then at most \((\log 4)/k\).
For \(F=\max_i F_i\), taking k near
\(\sqrt{n/\log(nF)}\), with at least one level, gives
\[
                     J\le\exp(O(\sqrt{n\log(nF)})).
\]
The counter still runs from n alone. The construction here serves
to bound its work. Growth of even \(F_0\) remains open.

## A connected finite input

Use T consecutive outputs of an isolated ordinary trajectory of
w particles, \(w\ge2\), normalized at the first particle. Assume
every cut meets somewhere in the interval. This is precisely the
condition on the selected right pieces. All rows are Catalan by
the [maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
Let p be the primitive period on this isolated orbit. First take
only the initial \(m=\min(T,p)\) outputs. They are distinct, still
see all contacts and determine the input by repetition through T.

For the local prefix count A, apply the
[endpoint definition](rank-merge.md) on just these m outputs to
ranges \(1,\ldots,b\), \(2\le b\le w\). As a scan formula let
\(L_a(t)\) be the latest contact through t, defaulting to zero.
Use \(L_w(t)=0\), and \(d_b(t)=\min_{a<b} L_a(t)\). Record the
first b positions at t exactly when
\[
                     \max(d_b(t-1),L_b(t))<d_b(t).
\]
Indeed an interval starting just after u has the required free
exterior and first complete coverage exactly when u is between
the two sides, including the left and excluding the right.

## Clip the left boundary and collect the final queues

Use the [chronological queues](rank-gap-leaves.md#order-the-ties-from-larger-to-smaller-cut)
on these m outputs, initializing all latest contact times to zero.
Every cut-one tick is a leaf since the second position is at most
one. On a contact at cut a move its nonempty queue to the first
cut b unseen since the preceding contact at a, or to w when no
such cut exists. Create a vertex marked by a and the first b
positions at this tick. Process simultaneous moves in decreasing
a. The order proof uses only the contact times, so every collected
list still spans consecutive leaves.

There are two changes to the packed graph.

* When a has no preceding contact in the interval, mark its vertex
  **first**. Its witness starts at output 1. This type occurs just
  once. All other contact vertices are **ordinary**.
* After output m collect each nonempty queue at \(a<w\) under a
  **final** vertex marked by a, using the full last row as its
  label. Append these vertices to the queue at w in decreasing a.
  They have no contact tick. They group existing leaves and create
  no extra leaf. Cut one has already drained.

Call M the number of types including these corrections. All true
contact vertices give prefix endpoints. There is at most one
extra first vertex per cut and at most \(w-2\) final vertices.
Consequently
\[
                M\le (w-1)A+2w-3,\qquad A\le(w-1)^2 M.      \tag{2}
\]
For the second inequality take a prefix witness \([s,t]\) of
width b. Follow the path from leaf s to the first vertex of
width at least b. This is an actual contact vertex at some
\(u\le t\). Indeed whenever the current width is smaller, its
cut has been free since s through the current tick and must
meet by t. From the first b positions at u one can now run the
isolated prefix to the first contact **at or after u** at a cut
j below b that first meets at t in the witness. The exterior b
remains free. Thus a type and the two integers b and j suffice.

## Intrinsic blocks and child lists

For an ordinary vertex on cut a at t, the preceding contact
\(s>0\) is recovered by the
[isolated inverse](rank-gap-descent.md#a-closing-row-recovers-the-preceding-gap).
All its children have preceding contacts at or after s. In
particular they are ordinary. The [child rule](rank-gap-root.md#all-incoming-edges-can-be-read-on-one-isolated-cycle)
therefore applies without change. The relative times of all leaves
and the entire word of the first b positions over their interval
are fixed by type. First and final types are unique within this
input. Their intervals and words need only be stored once here.
Their labels need not identify the same words across different
inputs.

For a nonleaf at cut a the leaf interval lies entirely in free
outputs at a. For a first or ordinary vertex these outputs precede
its closing tick and follow the preceding contact when present.
For a final vertex they come after the last contact at a, which
exists by connectedness. Its free stretch eventually closes too,
by periodicity of the full orbit. Until the close, particle
\(a+1\) stays at a fixed q. The first a positions evolve
autonomously through the first time their last particle reaches
\(q-1\). This last advance is unblocked. A repetition before
then would prevent this first hit. The closing row also differs
from every earlier free row. The positions are Catalan as a prefix
of the full trajectory. In particular for the leaf count l,
\[
                            l<\operatorname{Cat}(a).         \tag{3}
\]
This covers final queues even if the close is far beyond m.

The same argument makes the children in each list distinct,
including the final queues. Simultaneous events have distinct
cut labels. The true full-width vertices occur once by the
shortening to m, and the final vertices are distinct sinks too.
Thus the [path count](rank-gap-root.md) on these types counts
exactly m leaves.

The ordinary child lists have the same
[contiguous inclusion structure](rank-gap-leaves.md#sharing-ordered-lists-in-linear-size)
as in the packed graph. They cost at most M binary joins. The
first lists together use at most M entries since each has a
different child width a, with no repetitions inside a list.
The same is true separately for the final lists. Joining the
sinks costs at most M more. This gives at most \(4M\) time joins
for all prefix blocks. One can repeat the root word to length T
using binary doubling and one truncated copy.

## Cost of one level

Split each nonleaf's word immediately after rank a. On the left
concatenate its child words. On the right split at all cuts free
throughout this leaf interval. Each resulting piece has both
exteriors free and is connected internally. This uses the
actual leaf rows for final vertices too. Write \(J(C)\) for the
endpoint count on the whole input C of length T. With B ranging
over the selected nonsingleton child problems,
\[
                  J(C)\le 6w^2 M + \sum_B J(B).             \tag{4}
\]
Indeed the [time join bound](rank-gap-tapes.md#two-bounds-for-the-same-partition)
charges at most \(w^2\) endpoints per join and at most that many
per distinct leaf type. Spatial splits never cross an internal
cut of a witness. If \(T>p\), every witness has length at most p
because every cut meets within p outputs. All witnesses crossing
a period boundary can therefore be charged to the **same** join
of two copies of the shortened word. This accounts for the
remaining \(w^2\) in (4). Every local witness is valid in its
parent by the free exteriors, proving the lower bound in (1).

Finally a child of width r comes from a cut \(a\le w-r\).
By (3) its length is at most \(4^{w-r}\), and it never exceeds
the input length. On any path of k such steps the width losses
sum to at most n, so some loss is at most \(n/k\). All depth k
inputs consequently have length at most \(4^{n/k}\), giving
\(J(C)\le n^2 4^{n/k}\) there. By (2) each problem at depth i
has \(M\le3n F_i\) and at most \(nM\) children, also true of the
packed root. Iterating (4) through the first k levels now gives
(1).

## Measurements

The [scanner](rank_gap_finite.py) uses a literal packed root
partition and shortens each later problem at its first repeat.
For measuring maxima it compares identical normalized starting
rows and requested lengths only once per depth. Here are the
nonempty levels below the packed root at width 69. The columns
of maxima need not come from the same problem.

| Depth | Inputs | Largest width | Largest m | Largest M | Largest A |
|---:|---:|---:|---:|---:|---:|
| 1 | 5305 | 67 | 5686 | 1823 | 2258 |
| 2 | 45408 | 63 | 420 | 313 | 299 |
| 3 | 19383 | 55 | 396 | 129 | 111 |
| 4 | 4333 | 47 | 15 | 18 | 15 |
| 5 | 727 | 31 | 8 | 13 | 9 |
| 6 | 95 | 16 | 5 | 6 | 5 |
| 7 | 10 | 8 | 2 | 3 | 2 |
| 8 | 1 | 2 | 1 | 1 | 1 |

The [tests](rank_gap_finite_tests.py) take every Catalan start
through width 7 and all lengths through one cycle, plus repeated
cycles. They check rejection of disconnected intervals, every
prefix row against literal witnesses, the reconstructed trajectory,
the path count and (2) and (3). They also test shifted packed
laps through width 17 and the recursive measurements at width 25.

    python3 rank_gap_finite.py 25 31 35 50 69
    python3 -m unittest rank_gap_finite_tests rank_gap_tapes_tests

## A pooled alphabet with polynomial overhead

A second version selects subproblems by decreasing width. It
keeps one **true mark** \((a,y)\) globally, forgetting location,
the first-contact tag and the enclosing input. Final queues carry
no true marks. Let Y be the number of different true marks selected
by the following rules. Then
\[
       Y\le(n-1)J,\qquad
       J\le\sum_{(a,y)} (|y|-1)^2\le(n-1)^2 Y .              \tag{5}
\]
In particular the merge counter takes \(\operatorname{poly}(n)Y\)
bit work. The pooled alphabet and the separate counts in (1)
give different ways to study the growth question.

### The last leaf survives left clipping

For a true occurrence at t, call the difference between t and
its last leaf its age. The age is fixed by \((a,y)\) even across
inputs with different left boundaries. For cut one it is zero.
Otherwise look at the queues **just before** t. Queue a is nonempty
and the age is one plus the number of leaves still at ranks below a.

Compare two occurrences with the same mark, aligning their t.
Call the later of their two previous contacts h, using the
appropriate initial boundary for each missing previous contact.
Their first \(b=|y|\) particle positions agree over \((h,t]\)
by isolated inverse recovery. Cut a is free on \((h,t)\).
Every cut below a meets there because at least one child reached
a there in the occurrence with the shorter interval.

Track the leaf born at any time in \((h,t)\). The paths in the
two scans agree below a while each move there uses a previous
contact strictly after h. In particular all comparisons at cuts
below a have the same outcome, even if a move to a higher rank
could land at different destinations beyond a. If a move uses a
previous contact at or before h in one scan, it does in both.
**Such a leaf reaches at least a before t in both scans.** Indeed
any destination still below a has had no contact since h, and
must meet before t. That next move has the same property and
strictly increases rank.

Thus the leaves in this common interval that are still below
a agree exactly. In the shorter scan at least one leaf from this
interval is already at a. In the other scan the same leaf has
reached at least a. By queue order no earlier leaf in either
scan can still be below a. This proves the age assertion.
Equivalently one can count the trailing lower queues on the
isolated b-particle orbit, starting fresh just after the preceding
contact at a. The same comparison applies since this interval
extends at least as far back as the actual free outputs.

Consequently all occurrences with a fixed mark give **nested
suffixes** of a single word of b-particle rows on their leaf
intervals. They end at the same phase of the isolated orbit.
The longest available word represents them all.

### Selecting the problems

Start with the packed root. Use two changes to the earlier finite
scan. First, keep \(\min(T,2p)\) outputs so a witness crossing
a period boundary is present in full. Every witness has length
at most p, so all endpoint types are preserved. Repeated sink
occurrences are allowed here.

Second, write \(a_1>\cdots>a_k\) for the nonempty pending ranks
below w at the right boundary. Put \(a_0=w\), and let \(s_i\)
be the first leaf of the queue at \(a_i\). Take the ranks
\[
                        a_i+1,\ldots,a_{i-1}
\]
from \(s_i\) **through the end of the scan**. Both exteriors
stay free there. Indeed the queue at \(a_i\) has accumulated
since its last contact and the preceding higher queue started
even earlier. Split each strip further wherever a cut stays
free throughout. Send its nonsingleton components on as new
problems. The sum of their widths is at most w.

Process input widths in decreasing order. Retain the longest
leaf interval seen so far per true mark. At the end of width b
all marks of width b are settled, since a narrower problem
cannot contain one. For each such mark on cut \(a>1\), send
on just the right pieces of its longest interval as in the
[original partition](rank-gap-tapes.md#partition-the-rank-and-time-rectangle).
These pieces have width at most \(b-a\). Terminal strips also
have strictly smaller width than their input, so this is a
finite prescription.

There are at most \(n^2Y\) additional inputs. For each retained
mark the initial right pieces have total width at most n.
Follow only terminal steps after that. Total width never rises
from one generation to the next and there are at most n such
generations. The packed root has no pending queues. All inputs
are genuine isolated subintervals of the packed lap after
translation. In particular y at every selected true mark is a
global endpoint, giving the first inequality of (5).

### One charge for a seam in any enclosing problem

Follow any endpoint witness, starting at its first output. At
the top of a scan this output lies in a true full-width block
or in a pending queue.

* Inside a pending queue \(a_i\), cut \(a_i\) remains free
  through the end. On its right the witness must lie in one
  of the selected terminal strips with index at most i, since
  all those cuts remain free. Descend to its component there.
  On its left the first \(a_i\) particle positions evolve in
  isolation through the end. Choose the true child block in
  this queue containing the first output.
* For a true block of width b containing the first output, the
  range in question lies within b. If the witness **ends after**
  the block, charge it to the seam after this mark. The first
  b particles evolve in isolation throughout the witness. At
  the top level this follows from full width or the pending
  queue rule. Inside a true parent it follows from the free
  cut separating its children from its right pieces.
* Otherwise the witness is wholly inside the true block.
  Move it to the corresponding suffix of the longest retained
  block of this type. Its rows and internal contacts are
  unchanged. At cut one charge the single output to the mark.
  At a larger cut split spatially. On the right descend to a
  selected piece. On the left choose the child containing the
  first output and continue the true block rule.

Every descent reduces width, apart from moving from the top of
a scan to a block or substituting its longest representative.
Such substitutions are followed immediately by a charge or
a width reduction.

At a seam the last b-particle row before the seam is fixed by
the age assertion. As in the
[time join argument](rank-gap-tapes.md#two-bounds-for-the-same-partition),
a cut whose first contact ends the witness determines the
end phase by its first contact strictly after this seam. For
each such cut the possible ranges are nested as the start
moves back on the same isolated orbit. This gives at most
\((b-1)^2\) rows per mark across **all** enclosing scans.
A cut-one mark cannot receive a seam charge because every cut
below b already meets at its single output. Only its whole
row can qualify there. This proves (5).

### Checks for pooling

The [tests](rank_gap_finite_tests.py) also compare clipped ages
with the isolated trailing queues through width 7, and use the
pooled marks alone to cover every packed endpoint through width
17. The last column below omits the root and counts distinct
normalized input rows with requested lengths. The measurement
program scans each chosen input literally.

| n | Root M | Y | Further inputs |
|---:|---:|---:|---:|
| 19 | 179 | 276 | 93 |
| 25 | 239 | 444 | 172 |
| 31 | 1785 | 18864 | 6186 |
| 35 | 2538 | 39203 | 11929 |
| 50 | 4862 | 70702 | 26057 |
| 69 | 8821 | 183109 | 62165 |

    python3 rank_gap_finite.py --pool 19 25 31 35 50 69
