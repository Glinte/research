# Common boundary histories on one side of a closing contact

Consider G from the [first-mark forest](rank-gap-forest.md#a-test-with-one-group-and-one-binary-tree).
A group consists of first marks in one free rectangle, with the
same rank range \(a+1,\ldots,b\), closing cut c, site and rounded
duration k. Write t for the closing tick of a member. Its witness
is \((t-d,t]\), \(k\le d<2k\). The t are at least k apart.
The two sides of the contact are the ranks through c and the
remaining ranks of the rectangle.

Here is a sufficient condition for small G. If the individual
rank position words have subexponential factor ratios, it
suffices to exclude a pair of different histories in a narrow
strip on **one side** of c with the same boundary motions for
exponentially long windows. In fact exponential G would force
arbitrarily many such strips, with all combinations of their
histories present at actual marks. One strip has exponentially
many choices even after fixing the others.

With one extra observable bit per rank, the windows include
**every internal contact required by the witness**, even at
an exponentially large time scale k. Then independent choices
can be read at genuine [free stays](rank-gap-renew.md#the-exact-extensions-of-a-prefix-history)
of individual particles inside the strips. This strengthens the
[short local histories](rank-gap-density.md) under a hypothesis
on individual words. The growth of these parameters on the
packed inputs remains open.

## A bound for one strip

A window of radius L about t must fit in the rectangle.
For this group write \(Z(L)\) for the largest number of
different such centered words of one rank position \(P_i\),
taking at least one. Use any \(a<i\le b\). Two bounds are
\[
 Z(L)\le(2L+1)W,\qquad
 Z(L)\le(1+2L/k)V+2\quad(L\ge k).                             \tag{1}
\]
Here W bounds the factor ratios of the individual positions in
the rectangle. For V use the same test separately on each
\((P_i,C_c)\) with \(C_c=[P_{c+1}-P_c\le1]\).
The ratios count different factors of a given length divided by
that length. Enlarge the rectangle for these observations if
desired, up to the whole lap.

For the second bound take k windows of length \(2L+k\) containing
each centered word, with its start at offsets \(0,\ldots,k-1\).
In the k possible central slots the first contact is precisely t.
Thus different words and shifts all give different factors.
For windows touching a boundary, pad the observed word by k
special symbols on each side. This adds at most \(2k\) factors
at the requested length. If the rectangle itself is shorter
than \(2L+1\) there is no centered window to count.

Take any partition of the two sides into p nonempty consecutive
strips, none crossing c. For each strip freeze the first two
and last two rank histories on the entire window, using all
ranks when there are fewer than four. Let B be the largest
number of distinct central rows of that strip for one fixed
choice of these borders, maximized over strips. Take at least one.
For group size N,
\[
                 N\le 2(1+L/k)+(Z(L)^4 B)^p.               \tag{2}
\]
Indeed at most \(1+L/k\) marks per end lack a window.
The remaining central rows are distinct, and the strip
records recover them. Given the borders and central strip row,
the full strip history is forced. Sweep the interior ranks
between their known neighbors. In reverse order each rank gate
is again the same involution with the two neighbors fixed.
Consequently two different strip rows with common borders
stay different at each aligned time, forwards and backwards.
Keeping two border ranks on each end also permits **substitution**
of one strip for another in a finite history. Each gate at a
border sees either its original triple or a valid triple from
the substituted strip.

## A stronger necessary pattern

Suppose \(G\ge 2^{\epsilon n}\) on a subsequence and W is
subexponential there. Fix positive integers h and \(m\ge2\)
and a real \(\lambda>0\). There are constants \(\gamma,\rho>0\)
and an integer K, all independent of n. For all sufficiently
large n on this subsequence take a maximizing group. With
\(T=\lfloor2^{\gamma n}\rfloor\) one can select the following.

* Use disjoint windows of radius \(L=T\) about group members,
  inside their common rectangle. The two positions at the
  closing cut agree across all the windows.
* On **one** of the two sides take h disjoint strips of ranks,
  each of width at most \(\lambda n\) and at least \(\rho n\).
  The first and last two rank histories of each strip agree
  throughout the windows. The first strip has at least T
  alternative histories, each other strip at least m.
* Every combination occurs in at least T selected windows.
  These are actual first occurrences on the packed lap.
* In any strip compare any two alternatives. At **any pair
  of times** in the windows the internal rank gaps clipped at
  K differ at at least \(\rho n\) indices. One can even take
  separate [staggered sections](rank-gap-density.md#what-must-occur)
  of the two histories. Consecutive sampling times along the
  ranks may stay fixed or decrease by one, with at most
  \(\rho n\) decreases in each section.

If V is subexponential instead, take \(L=4kT\). The same
assertions apply, with the clipped separation required on
the radius-T windows about the close and about the preceding
contact, allowing comparison across the two windows. On the
entire longer interval the alternatives at each strip still
differ at all aligned times. The actual d is common since
the two central rank trajectories are fixed. Every internal
cut of every strip meets in \((t-d,t]\). One can select two
alternatives at each strip and read their independent choices
by **one split bit each on a common free stay** as proved below.
This longer version also follows under W when
\(k=2^{o(n)}\) along the subsequence.

Thus in either version it suffices to rule out even one fixed
h, m and \(\lambda\), for all positive exponential rates.
Together with the [local branching bound](rank-gap-forest.md#a-test-with-one-group-and-one-binary-tree),
a subexponential bound on G and on one fixed-depth duration
would suffice for subexponential counting. This does not
assume a bound on the productive prefix graph.

### Keeping the same boundaries

All logarithms in the proof have base two. Take \(\gamma\)
sufficiently small, specified after the strip sizes. Either
choice of L gives \(L/k\le 4T\). Remove marks without a
window and greedily retain disjoint windows, losing a factor
at most \(1+2L/k\) by spacing. At least \(2^{\epsilon n/2}\)
remain. Since their central rows differ, on one side there
are at least \(2^{\epsilon n/4}\) different projections.
Keep one representative of each. This side has width at
least \(\theta n\) for some fixed \(\theta>0\), by the
sorted-row bound \(\binom{n+w}w\) at width w.

Use h nested equal partitions of this side into
\(p_1,\ldots,p_h\) strips. Take these to be increasing powers
of two, rounding each partition point down. These numbers
are constants. Each strip in partition i has central row
alphabet size at most \(2^{f_i n}\) by the same sorted-row
bound, where \(f_i=O((\log p_i)/p_i)\). Put
\(\beta=\epsilon/(32(h+1))\).
Choose the \(p_i\) successively large enough that
\[
  2/p_1<\lambda,\qquad
  f_i<\beta/2,\qquad
  m\sum_{j>i} f_j <\beta/(4p_i).
\]
For instance each new term can be made smaller than
\(\beta/(8hm p_i)\) for every earlier i. All widths are at
least \(\theta n/(2p_h)\) for large n.

Freeze the first and last two rank histories for **all** the
strips in these partitions, and both ranks at c, by taking a
largest class. The number of ranks frozen is at most
\(F=2+4\sum_i p_i\). Each costs at most
\(\gamma n+o(n)\) bits by (1) or the ordinary bound using W.
Choose \(F\gamma<\epsilon/16\). We retain at least
\(2^{(h+1)\beta n}\) projections. In particular this use of
the rank factor ratios costs nothing proportional to k in
the longer version.

In fact one can drop the assumption on V for the longer
version and require just
\[
 \limsup_{\alpha\downarrow0}\limsup_{n\to\infty}
   \frac1n\log_2\left(\max_{\text{groups}}
                 Z(4k\lfloor2^{\alpha n}\rfloor)\right)=0.    \tag{3}
\]
One may take the upper limit along positive rational exponents.
Indeed it is enough to make
the cost per rank smaller than \(\epsilon n/(16F)\).
This only measures histories at first marks. Condition (3)
is necessary for subexponential G since \(Z(L)\le G\).
In combination with exclusion of the stated product,
including its exponential multiplicities, it gives an
equivalent test. Subexponential G excludes such a product
by counting its windows alone.

### Keeping alternatives far apart in time

In a strip with frozen borders fix one history. The number
of other central rows failing the clipped separation from
this history is at most
\[
 (4T+2)^2
 \left(\sum_{j\le \rho n}\binom nj\right)^2
 \sum_{j\le(\rho+2/K)n}\binom nj\binom{n+j}j .               \tag{4}
\]
Indeed specify the two sampling schedules, each by its first
time in the allowed windows and the positions of its decreases.
Section positions are ordered by the rank sweep and their
gaps sum to at most n. The unclipped gaps can differ either
where the clipped values differ or where one reaches K.
Specify these indices and the replacement gaps of total at
most n. The first position is known from the frozen border.
The whole section recovers the central row. Undo all interior
updates down to the beginning of the common window, in
decreasing time and then decreasing rank. At an update the
left rank at that time and the right rank a tick earlier
are available by the allowed time differences or by the
frozen border histories. Then sweep to the center.

Taking \(\rho,\gamma\) sufficiently small and K sufficiently
large makes (3) at most \(2^{\beta n/(8p_h)}\) by the binomial
bound. This choice can also ensure \(\rho<\theta/(2p_h)\)
and \(\gamma<\beta/(8p_h)\). It is important here that
even when d is large the test uses only \(O(T)\) permitted
starting times for a schedule.

### Making all combinations occur

Work down through the partitions, choosing one new strip
per level. At level i a family of at least
\(2^{q\beta n}\) projections remains, \(q=h+2-i\).
Earlier strip rows have been fixed along this branch.
For each available strip in partition i discard projections
whose value there occurs fewer than \(2^{(q-1)\beta n}\)
times in this family. The union of the discards costs at
most \(p_i2^{(q-1/2)\beta n}\) projections. Available means
disjoint from all earlier choices. These strips together
with the fixed ones cover the side by nesting.

Some available strip therefore has at least
\(2^{\beta n/p_i}\) different surviving rows. Otherwise the
product of the remaining alphabet sizes is too small, since
\(q\ge2\). For each surviving row continue with its **whole**
fiber in the original family at this level. At the end every
leaf still has at least \(2^{\beta n}\) realizations.

Now work upwards. For every choice here the already processed
lower levels offer a common list of strips and m alternatives
at each, allowing every combination. This prescription costs
at most \(O(1)+mn\sum_{j>i} f_j\) bits, since a strip's central
row determines its history with the common borders. Take a
largest class with one prescription. At least
\(2^{\beta n/(2p_i)}\) choices remain. Greedily enforce the
separation using (4). There are enough choices for m at each
lower level and T at the top. This proves the product assertion.

## Reading the choices at free stays

Take two alternatives in any one strip of the longer version.
The first two rank histories agree, hence so does the first
rank's right split word. Apply the
[follower decoder](rank-gap-renew.md#the-exact-extensions-of-a-prefix-history)
within this strip starting on the full common interval.
At each successive rank shorten by \(n+1\) ticks on each side.
The interval still contains the entire witness, since the total
trim is at most \(n(n+1)\) per side. The no-tie exception cannot
arise because every internal cut makes contact in the witness.

At the first different profile the position and blocked-stay
tag of that rank are identical and the schedules of requested
bits agree. There must be a difference somewhere, or the central
rows would coincide. Thus one fixed input time gives different
right splits in the two alternatives and both make a free stay
on the next tick. Taking this time separately for each strip
gives independent choices in the actual histories. This need
not put the free stays inside the original witness, but the
reconstruction only needs the witness and \(n(n+1)\) extra
ticks on each end.

## A literal ambiguity at width 31

The [scanner](rank_gap_drive.py) takes two first marks in one
group and asks for disjoint symmetric windows containing their
witnesses. It maximizes the radius for a strip on either side
with equal two-rank borders and different central rows. This
finite test omits the requirement of a common closing drive
away from the central output and the distance test.

| n | Largest radius | Centers | Group cut | Rounded duration |
|---:|---:|:---|---:|---:|
| 19 | 2 | 147, 283 | 7 | 1 |
| 25 | 15 | 1404, 1872 | 8 | 16 |
| 31 | 32 | 8432, 106870 | 30 | 8 |
| 35 | 8 | 70232, 70263 | 17 | 1 |

At width 31 the witnesses both last 14 outputs and have full
width. The strip on ranks 16 through 30 has identical borders
through all 65 outputs. Even the whole exterior agrees.
The sets of its clipped gap words at threshold two on those
outputs are disjoint between the two histories. At the close,
ranks 20 and 21 occupy sites \((17,17)\) and \((17,18)\)
respectively. Rank 20 makes a free stay on the next tick in
both cases, so the two right split bits differ. The
[tests](rank_gap_drive_tests.py) check these claims and compare
the radius calculation with exhaustive scans through width 13.

    python3 rank_gap_drive.py 19 25 31 35
    python3 -m unittest rank_gap_drive_tests
