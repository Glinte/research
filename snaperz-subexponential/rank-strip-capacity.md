# Overlapping tests for repeated excursions with an unchanged buffer

In the [clock test](rank-strip-clocks.md) one varies the return
time to a prefix inside one larger occurrence. Large periods on
the next ranks can distinguish the returns. Here we also vary
the **larger occurrence**. Then the next ranks must distinguish
both choices, or give us repeated excursions with the same
motion on those ranks. We can charge a rank interval to several
such tests by Hölder's inequality.

Let p be the packed period, M the size of the
[productive graph](rank-gap-root.md) and J the
[merge count](rank-merge.md). Use binary logarithms and
\[
             \alpha=4,\qquad
             \alpha=\sqrt{27/4}\ \text{at even widths}.
\]
Suppose \(\log M=o(n)\). Let d satisfy
\[
                     \log(2+M/n)=o(d),\qquad d=o(n).
\]
Here are two consequences.

* If the number of copies in the test below is \(2^{o(d)}\)
  for a buffer at least as wide as the changing strip,
  then \(p\le\alpha^{n/2+o(n)}\) and
  \(J\le\alpha^{n/3+o(n)}\).
* If it is \(2^{o(d)}\) for each fixed ratio of strip width
  to minimum buffer width, then \(p=2^{o(n)}\). For the
  [two-mask counter](rank-local-pairs.md) one can restrict
  this test to returns carrying many fresh starts at a site
  farther right. **No separate period bound** for the buffer
  or any of its parts is needed.

This gives a necessary pattern even on trajectories with
very large isolated periods. Neither the M bound nor a
sufficient bound on these copies is established here.

## The test

Take a positive integer k. Let \(A_{d,k}\) be the largest
number of disjoint copies described below, taking at least
one. Work on ordinary outputs 1 through p, with ranks
starting at one. Use cuts
\[
               a<b<u,\qquad b-a\le kd,\qquad u-b\ge d .
\]
Cut n is treated as free.

1. Choose one interval I where cut u stays free and the
   rows through u are distinct. Take complete maximal free
   excursions at a, each of length at least \(4^d\), with
   both flanking contacts inside I.
2. On these excursions require the **same prefix through a**
   and the same stationary position of rank \(a+1\).
   The excursions have equal lengths. Cut b stays free
   throughout each excursion.
3. At every aligned output, the strips \((a,b]\) have
   pairwise distinct rows. On the buffer \((b,u]\) require
   **identical histories**. These comparisons use absolute
   positions.

Cut b can meet *between* the excursions. This relaxation
from the clock test is important. It permits different
phases at the beginning of a b-gap to compensate for the
different elapsed times before an a-gap.

## A finite bound for an arbitrary set of marks

Use the ordered [forest of occurrences](rank-gap-leaves.md),
taking either all sinks as roots or just the children of one
fixed occurrence v of a nonleaf. Let W be the common root width,
respectively n or the cut of v. Mark any nonempty subset of
the outputs of this forest. Write m for its size and
\(m(V)\) for the number of marks below an occurrence V.
Choose integers \(1\le d\le n,\ L\ge4^d,\ h\ge2\). Put
\[
\begin{aligned}
    B&=\lceil W/d\rceil,\qquad Q=\binom{n+d}{d},\\
    G&=M L\,3^B
        \binom{M+2B}{2B}\binom{n+B}B\binom{2n+B}B .
\end{aligned}
\]
We define multiplicities \(r_i(t)\ge1\) on windows of h
successive choices on the path of a mark t. Every multiplicity
greater than one gives actual copies in the test, with the
width restriction quantified below. Write
\(S(t)=\sum_i\log r_i(t)\).

**Theorem.** For any marks,
\[
       \sum_{t\ {\rm marked}} 2^{-S(t)/h}
               \ \le\ G Q^{h-1}(5^B\alpha^W)^{1/h}.             \tag{1}
\]
In particular a uniform upper bound s on S, even on just a
fraction f of the marks, gives
\[
 \log m\le\log(G/f)+(h-1)\log Q+
             \frac{W\log\alpha+B\log 5+s}{h}.                 \tag{2}
\]
Two useful bounds on S are
\[
\begin{aligned}
  h=2:\quad S(t)&\le (W/d)\log A_{d,1},\\
  h\ge2:\quad S(t)&\le (W/d)\log A_{d,k}
             +(h-1)\log\binom{W+R}R,\quad
      R=\left\lfloor\frac{(h-1)^2 W}{k}\right\rfloor .
\end{aligned}                                                  \tag{3}
\]

### Taking width steps from the top

On the ascending path of t let Y be its last occurrence
with fewer than L marks. It exists since a leaf has just one
mark. Keep the path strictly above Y. Starting from the top
of this retained path, group consecutive vertices downward
as long as their widths differ from the group's first width
by **less** than d. Start a new group at the next vertex,
and repeat to exhaustion.

Number the groups in ascending order, with endpoints
\(X_i,Z_i\) of widths \(a_i,b_i\), respectively, for
\(1\le i\le s\). Thus
\[
        b_i-a_i<d,\qquad b_{i+1}-b_i\ge d,\qquad s\le B.
\]
There is a single edge from \(Z_i\) to \(X_{i+1}\).
Either endpoint can coincide with its partner in a group.
Each of these occurrences has at least L marks.

Record the type of Y and all the endpoint types. The latter
form a list sorted by width, with equal widths only when
the type repeats. Padding by a null symbol costs at most
\(\binom{M+2B}{2B}\) possibilities. Also record for each i

* the stationary position \(q_i\) of rank \(a_i+1\) on
  \(X_i\), using W for \(a_i=W\),
* \(\lfloor\log m(X_i)\rfloor\).

Both lists are nondecreasing. All first positions can be
read on the output t itself, and \(p<4^n\). This gives
the last two binomial factors of G.

For fixed endpoints, a choice in group i gives the path
from \(X_i\) to \(Z_i\), equivalently the location of that
copy in \(Z_i\). For \(a_i<b_i\) restrict to copies with
the recorded \(q_i\). These locations are intrinsic to the
type of \(Z_i\), since it fixes the entire history through
\(b_i\) on its leaf interval. Record whether the chosen copy
is first, last or strictly interior in this restricted list.
Use first for a singleton or for \(a_i=b_i\).

We have now used at most \(G/L\) records. With a record
and all s choices fixed, the occurrence Y is determined.
Indeed the roots have distinct types, the connectors between
groups are fixed and there are no parallel edges. Thus at
most L marks remain possible. This argument also covers an
empty retained path. We do not have to specify a time offset
inside Y, which may have very few marks compared with its span.

### What an interior location supplies

The first rows of \(X_i\) agree through \(a_i\) over all
its copies in \(Z_i\). When \(a_i<b_i\), the copies use
different rows on \((a_i,b_i]\), by
[distinctness on a leaf interval](rank-gap-products.md#copies-at-offsets).
In particular there are at most Q choices in a group.

For any interior location, extend \(X_i\) to its whole
free excursion at \(a_i\). All copies with the recorded
\(q_i\) use the same autonomous excursion below \(q_i-1\)
at the same offset, by the
[excursion identity](rank-prefix-excursions.md#why-entire-lists-can-be-erased).
They use different excursions because the prefix row cannot
repeat within one. Only the two end locations could have a
flanking contact outside \(Z_i\). Thus the entire excursion
and both flanks of an interior location lie in \(Z_i\).

### Charging both choices to the next ranks

Fix a record. Consider a window of groups \(i,\ldots,j\)
of length h. Condition on **all choices strictly above j**,
so we have one occurrence of \(Z_j\). Admit any window tuple
that extends to a marked path with the record and these
higher choices. Earlier choices below i need not agree.

Use the ranks
\[
                         (b_{j-1},b_j]
\]
as the buffer. Find the first interior location index l
in \(i,\ldots,j-1\) using the record. Read the buffer row
at the **first output of \(X_l\)** in each tuple. If no such
index exists, read it at the first output of \(Z_{j-1}\).
All these outputs are determined by the choices in the
window and the given higher choices. For t let \(r_i(t)\)
be the number of admitted tuples giving its reading.

For fixed lower choices \(i,\ldots,j-1\), the different
choices at j give different readings. The offset in
\(Z_{j-1}\) is fixed, so the first \(b_{j-1}\) positions
agree, but rows through \(b_j\) cannot repeat inside \(Z_j\).
Hence if there is no interior l, the multiplicity is one.

Otherwise every tuple giving the same reading uses a
different lower path from \(X_l\) to \(Z_{j-1}\). The
groups before l are forced by their first or last labels.
The positions through \(b_{j-1}\) are different across
these lower paths at every aligned output of the full
excursions. Indeed all the lower paths fit in *one* copy
of \(Z_{j-1}\), which has distinct rows there. Its entire
prefix history is the same in all its occurrences.

The actual buffer histories agree on the whole excursions,
since they agree on the sampled row and both their exterior
cuts are free there. This uses isolated evolution in both
directions. The positions through \(a_l\) also agree by
the excursion identity. We obtain the desired copies with
\[
     I=Z_j,\qquad a=a_l,\quad b=b_{j-1},\quad u=b_j .
\]
They are disjoint, since they are distinct complete gaps
of one cut. Every \(X_l\) has at least L actual marks by
admissibility. Their mark counts differ by less than a
factor two. One contains the original mark t.

This is why we conditioned only on higher choices.
Requiring identical lower choices could make the tuples
artificially rare, while moving to a different occurrence
of \(Z_j\) could lose the marks.

### How many buffer rows are available?

For \(1\le i<s\) let \(v_i\) be the position of rank
\(b_i+1\) on \(Z_i\), and set \(v_s=W\). These positions
are fixed by the record. Indeed the parent \(X_{i+1}\) on
the connector closes the gap at \(b_i\) and its type gives
the corresponding stationary right position by the
[closing rule](rank-gap-exposure.md#which-positions-to-expose).

For the window ending at j all readings of the buffer lie
in the fixed site interval \([v_{j-1},v_j)\). Let \(C_j\)
bound the number of possible rows on that interval with
mass \(r=b_j-b_{j-1}\) and site length \(e=v_j-v_{j-1}\).
We may take \(C_j=2^{r+e}\) by the elementary pile count.
At even width we may instead take
\[
                    C_j=5(\sqrt 3)^r(3/2)^e .
\]
Indeed in either [even sector](defect-front.md) each pair
is either zero followed by even, or two odds. The interval
can be padded at its ends with at most two zeros to complete
the pairs. The missing left neighbor is empty by the free
cut. The last site before a genuine right boundary is empty
too, so a pair starting there can use zero in place of its
neighbor. At the outer endpoint W the rank bound and free
exterior likewise allow padding by zero. The series by mass
of one pair is
\[
                  (1-z^2)^{-1}+z^2(1-z^2)^{-2}
                         =(1-z^2)^{-2}.
\]
Evaluate at \(z=1/\sqrt3\), allowing two alignments and
the extra sites. This gives the stated bound. Since the
buffer site intervals are disjoint, as are the rank intervals,
\[
                     \prod_{j=h}^s C_j\le5^B\alpha^W .         \tag{4}
\]

### Overlapping windows

For a fixed higher context, the sum of \(1/r_i\) over
admitted tuples in one window is exactly its number of
distinct readings, at most \(C_j\). Color the windows
by their starting index modulo h. Windows of one color
are disjoint. Partition the groups for that color into
those windows and the uncovered single groups.

Sum the product of \(1/r_i\) over windows of that color,
over all complete choice sequences admitted by the record.
This sum is at most the product of their \(C_j\)'s times
Q for each uncovered group. To see it, assign the choices
from higher to lower indices. At any window the total weight
of next options conditional on the choices so far is at most
\(C_j\), regardless of their possible continuations. At a
single group the corresponding bound is Q. Multiplying
these conditional bounds gives the assertion.

Take the geometric mean of the h bounds. Hölder gives
an upper bound on the sum of \(\prod_i r_i^{-1/h}\)
over the complete sequences. Every window contributes
its \(C_j^{1/h}\) just once. The average number of uncovered
groups per color is at most \(h-1\), since for \(s\ge h\)
there are \(s-h+1\) windows in all and each covers h groups.
This also holds for \(s<h\). Apply (4), allow the final
L marks per sequence and sum over at most \(G/L\) records.
This proves (1).

### Very wide windows

Let \(k_j'\) count the possible choices in group j within
the fixed record. For any set D of groups, with total
varying rank mass \(R'=\sum_{j\in D}(b_j-a_j)\),
\[
                \prod_{j\in D} k_j'\le\binom{W+R'}{R'}.      \tag{5}
\]
Indeed one can concatenate arbitrary choices of the sorted
positions on \((a_j,b_j]\) at the first output of \(X_j\).
These lists lie in the ordered disjoint site intervals
\([q_j,v_j)\), and each identifies its group choice.
This only counts tuples, without assuming independent choices
realizable under the mark restrictions.

For \(h=2\) every changing strip has width less than d, proving
the first bound in (3). For general h the changing strip of
a window has width at most \(b_{i+h-2}-a_i\). These rank
intervals overlap at most \(h-1\) times, so at most
\((h-1)W/(kd)\) windows have this upper bound larger than kd.
On all others use \(r_i\le A_{d,k}\), with at most \(W/d\)
windows in total.

In a wide window \(r_i\) is at most the product of \(k_j'\)
over its first \(h-1\) groups. The final choice is unique
given these and the reading. The union of the charged groups
has total varying rank mass at most
\((h-1)^2 W/k\), since each uses fewer than d ranks. Each
group is charged at most \(h-1\) times, so (5) proves the
second bound in (3).

## Rates for the packed counters

Take \(L=4^d\), use all outputs of the forest as marks and
assume the growth conditions at the start. Then
\(\log G+\log Q+B=o(n)\), uniformly for \(W\le n\).
For instance the cost of the endpoint records is
\(O((n/d)\log(2+dM/n))\), and
\(\log Q=O(d\log(2+n/d))\).

If \(\log A_{d,1}\le\lambda d+o(d)\), putting \(h=2\)
in (2) gives
\[
       \log m\le cW+o(n),\qquad c=(\log\alpha+\lambda)/2.       \tag{6}
\]
At the root this bounds p. At a vertex v with cut W it
bounds its span. Each [right piece](rank-gap-tapes.md)
there has at most \(n-W\) particles, hence its number
of distinct rows over that span is at most both
\(2^{cW+o(n)}\) and \(2\alpha^{n-W}\). The second follows
from the Catalan or even-sector bound, since translation
at free cuts preserves the sector condition. Optimizing
in W and applying the [piece bound](rank-gap-tapes.md#two-bounds-for-the-same-partition)
for J gives
\[
             \log J\le
                \frac{c\log\alpha}{c+\log\alpha}\,n+o(n).      \tag{7}
\]
Only a polynomial in n times M is paid outside the largest
piece count. This proves the claimed half and third exponents
when \(\lambda=0\).

Now suppose \(\log A_{d,k}=o(d)\) for every fixed k.
For any fixed h first apply (2) and (3), take upper limits
after dividing by n and then let k tend to infinity.
The last term in (3) divided by n tends to zero by the
binomial estimate with \(R/n\le(h-1)^2/k\).
Consequently \(\limsup(\log p)/n\le(\log\alpha)/h\).
Letting h tend to infinity gives the second assertion.

## Many local changes around the same marked output

There is a stronger necessary pattern if \(m\ge2^{\epsilon n}\).
Fix \(0<\theta<1\). Under the same M and d assumptions, at
all but an exponentially small fraction of the marks there
are at least \(c_0 n/d\) **disjoint** intervals of ranks
\((a,u]\) passing the test with
\[
     c_0d\le b-a\le C d,\qquad d\le u-b\le C d,\qquad
                   \#\text{copies}\ge2^{c_0d}
\]
for constants \(c_0,C>0\) depending on \(\epsilon,\theta\).
For each interval the copies include the excursion containing
the given mark. At a common offset of each excursion there
is a subinterval X with between H and \(2H\) marks,
\(H\ge m^{1-\theta}\). On the selected copy it contains
the given mark. The enclosing interval I has at most
\(H2^{Cd}\) marks and at most \(|X|2^{Cd}\) outputs. For
higher selected rank intervals the X containing the mark
encloses I of every lower interval.

For the proof use \(L=\lceil m^{1-\theta}\rceil\), which
exceeds \(4^d\) at large n. Choose h fixed with
\((\log\alpha)/h<\epsilon\theta/4\). By (1) the fraction
with \(S(t)<h\epsilon\theta n/4\) is exponentially small,
since the factor L costs just \(m^{1-\theta}+O(1)\).

Along any remaining path the sum over **any** \(\eta n/d\)
or fewer windows of \(\log r_i(t)\) is bounded by
\[
          (h-1)\log\binom{n+\lfloor\eta(h-1)n\rfloor}
                                  {\lfloor\eta(h-1)n\rfloor}.
\]
This follows from (5) just as for wide windows. For small
fixed \(\eta\) the bound is less than \(h\epsilon\theta n/16\).

Discard windows where the interval from \(a_i+1\) through
\(b_{i+h-1}\) uses more than \(C_1 d\) ranks, or where
the corresponding site interval \([q_i,v_{i+h-1})\) has
length greater than \(C_1 d\). Also discard windows where
either mark count or span drops by a factor exceeding
\(2^{C_1d}\) from \(Z_{i+h-1}\) to \(X_i\).
There are at most \(\eta n/d\) such windows in total
for large fixed \(C_1\). Indeed rank and site intervals
overlap at most h times and the total log drops are each
at most \(h\log p<2hn\) by nesting in each color.

A positive multiple of \(n/d\) remaining windows must have
\(\log r_i(t)\ge c_1 d\) for some fixed \(c_1>0\).
Otherwise their contribution would again obey the small
subset bound, and all other windows together would contribute
at most \(2c_1 n\). In these windows the varying strip has
width at least \(c_2 d\) for some fixed \(c_2>0\), since
its distinct rows lie in \(C_1d\) sites. A sorted list of
at most \(c_2 d\) positions in that many sites has fewer
than \(2^{c_1d}\) possibilities for small enough \(c_2\).

Take a largest color among these windows. Their rank intervals
are disjoint. Use \(X=X_l\) from the reading and the dyadic
mark count recorded there. The drop bounds give the stated
sizes, increasing C. Windows in the same color have the
required containment by the order of the groups. This proves
the pattern, without assuming anything about the buffer clocks.

For the [fresh-start application](rank-strip-density.md#a-test-using-a-site-beyond-all-the-selected-strips),
exponential two-mask factor ratio with small M gives such a
marked set inside one nonleaf vertex occurrence. Take the
children of that occurrence as roots. Every changing strip
and every unchanged buffer then lies on the left of the
source of the fresh words. Each X has at least \(H-1\)
whole disjoint fresh factors at that site, losing at most
one across its right endpoint. Excluding this pattern
would suffice for subexponential work of the two-mask
counter under the M hypothesis.

## Small checks

The [path audit](rank_strip_capacity.py) expands a supplied
lap and evaluates the conditional tables directly. The
[tests](test_rank_strip_capacity.py) check the width groups,
coverage of all marks, the small-occurrence bound and the
per-color sums with exact rational arithmetic through width
17 on full and sparse mark sets.

For a separate short example take width 33 and mark five
outputs beginning at each of

    15980 16012 16044 16078 16110 16144 16180 16214 16246 16280 16312

Use \(d=13\) and a small-occurrence threshold of **two**.
The partition and table calculation work with that threshold,
while the \(4^d\) excursion-length guarantee does not apply.
One record has eleven lower choices ending at width 20.
The final thirteen ranks distinguish all eleven. A separate
abstract table checks compensation between lower and upper
choices and removal of one choice by a mark restriction.
It makes no claim that this compensation example is a packed
trajectory.

    uv run --locked pytest -q test_rank_strip_capacity.py
