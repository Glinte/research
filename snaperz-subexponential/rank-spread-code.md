# Distinguishing the same windows on a whole interval of edges

Suppose the [two-edge score](rank-local-pairs.md) D is
exponential in the width n. One can find exponentially many
disjoint time windows and a **contiguous interval of linearly
many edges**. At each edge choose one direction of time. The
single collision bits there distinguish the same windows at
every edge, even after exponentially many edits.

In each window there are exponentially many separate places
where **all** the chosen readings distinguish it at once.
Even moving to an arbitrary edge in another window and
changing direction fails to match the reading at such a place.
We quantify the allowed changes of timing below. The windows
can be much longer than their edit distances, so this conclusion
by itself does not give large individual factor ratios.

For windows of length at most a constant times n there is
also a [linear distance conclusion](#the-linear-time-case)
at the original time scale. It forces positive temporal
entropy in a stationary limit of actual packed histories.

## The common observations

Use the packed inverse lap with the root at time zero. Number
the sites from zero. The mask \(M_i\) is one when both sites
\(i-1,i\) are occupied, with exterior masks zero. Write
\(N_i(t)=M_i(-t\bmod p)\), where p is the period. Use the same
time coordinates for both readings, increasing t even in N.
D is the maximum over sites j and positive k of the number
of distinct nonwrapping k-words on \((M_j,M_{j+1})\) divided
by k, with minimum one.

**Theorem.** Fix \(0<\epsilon\le1\). Suppose a site j and
length k give at least \(k2^{\epsilon n}\) distinct words.
There is \(c>0\) depending only on \(\epsilon\) such that,
for all sufficiently large n, the following hold. Set
\[
             Q=2^{\lfloor\epsilon n/128\rfloor}.
\]

* For some \(L\ge Q(k+n+1)\) there are at least \(2^{cn}\)
  disjoint windows of length \((Q+4)L\). In a window starting
  at \(t-L\) use the Q slots \(t+qL,\ 0\le q<Q\). A reading
  at a slot has length \(W=2L+n+1\).
* Take \(b=\lfloor\beta n\rfloor\) for a sufficiently small
  fixed \(\beta>0\). Use either the b edges immediately to
  the right of site j with the M reading throughout, or the
  b immediately to its left with one choice of M or N at
  each edge. These edges are internal. The choices apply
  to every window and every slot.
* In each window mark at least \(2^{cn}\) slots with disjoint
  W-tick intervals. At any marked slot **each** chosen
  reading is absent at **every** slot of every other window,
  even allowing any edge there, either reading there and any
  displacement of its start by at most Q ticks in either
  direction. Each marked slot contains the start of a first
  occurrence of a target k-word within its first L ticks.

Consequently any two windows on any one chosen reading have
edit distance at least \(2^{cn}\), where insertion, deletion
and substitution each cost one. The second window can even
use another edge and direction. In fact if an edit alignment
costs less than both Q and the number of disjoint marked
intervals, at least one such interval is copied intact. Its
start moves by at most Q, contradicting absence at the
corresponding slot. Reduce c as needed. At least half the
edges use the same direction. If that is N, reflect all
windows and reverse all words to get this last distance
conclusion on M alone. Drop the one possible window through
time zero if necessary to avoid wrapping.

## An estimate for one slot

Take U disjoint windows in time, each with at least one
and at most Q slots. Let the observation length be
\(W=h+n+1\). Only use slots whose W ticks fit in their
window. A slot is fresh if a target k-word wholly inside
its first h ticks occurs there for the first time on the
lap. Its start within the slot may vary. For any
\(l\le j<r\) a fixed triple of W-words
\[
                         M_l,\quad N_l,\quad M_r
\]
can occur at fresh slots in at most
\[
                    (n+1)\binom{n+r-l}{r-l}                 \tag{1}
\]
different windows. Indeed supply the initial mass strictly
before l and the initial row on sites \([l,r)\). These
choices give the stated bound. By the
[exterior decoder](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
the two left words give the incoming fluxes for h ticks.
The right mask and these fluxes determine the entire strip
and the target throughout those ticks. If two windows
give the same data, the fresh word in the later one already
occurs in the earlier one at exactly the same relative
position in the slot. There is no factor h to pay.

For each window make a dictionary of at most J binary words
of length W containing all its slot readings at all edges in
both directions. It can contain additional words. Call a word
frequent if it is in at least \(U/B\) window dictionaries,
for a parameter \(B\ge1\). At most JB words are frequent.

Use the b possible left edges \(j-b+1,\ldots,j\) and b
possible right edges \(j+1,\ldots,j+b\), clipping at the two
exteriors 0 and n, retaining an exterior if reached. A fresh
slot fails our selection if it has both

* a left edge with both readings frequent, and
* a right edge with M frequent.

By (1), discard **all** windows with any failed slot at a
cost of at most
\[
             b^2(JB)^3(n+1)\binom{n+2b}{2b}.                \tag{2}
\]
In each remaining fresh slot either every right M is rare
or at every left edge at least one reading is rare. No rare
choice can use an exterior since the zero word is in
every dictionary.

Suppose at least \(U/2\) windows remain, each with at least
G fresh slots. There are at most \(A=1+2^b\) choices of
side and readings. Keep one choice occurring at least
\(G/A\) times in each window, separately, then retain
\(V\ge U/(2A)\) windows with the same choice. In
each, keep the slots using this choice.

Join one of these V windows to another if some chosen reading
at a kept slot belongs to the other's dictionary. The number
of directed edges out of each window is at most \(bQU/B\).
Forgetting directions and taking an independent set retains
at least
\[
                       \frac{V}{1+2bQU/B} .                  \tag{3}
\]
For example, order the vertices uniformly at random and
keep a vertex when it comes before all its neighbors. The
expected count is \(\sum_v 1/(1+\deg v)\). Convexity gives
(3). All the kept readings now avoid all the other
dictionaries simultaneously.

## Finding many slots in each window

Mark the first start of every target word. Partition the
whole lap into bins of \(Q(k+n+1)\) ticks. Pad the final
bin and add empty bins to reach a power of two. At least
\(2^{7\epsilon n/8}\) bins contain marks for large n, by
dividing the count by the bin size. Use their binary tree
as in the [disagreement argument](rank-clock-waves.md#finding-enough-first-occurrences).
Its height is at most \(2n+1\) since \(p<4^n\).

Descend \(a=\log_2 Q\) levels at a time. At some such step
at least \(2^{\epsilon n/2}\) nodes each have at least
\(G=Q^{\epsilon/16}\) marked descendants a levels below.
Otherwise, writing R for the number of nodes with a mark
below them, each step gives
\[
                  R_{\rm next}\le GR+Q2^{\epsilon n/2}.
\]
There are at most \((2n+1)/a\) full steps. Including a
final partial step costing at most Q, the total marked
bins would be at most
\[
             (2n+2)Q^2 2^{\epsilon n/2+\epsilon(2n+1)/16},
\]
a contradiction. Here a marked descendant need only
contain a mark somewhere among its bins.

Each of the selected nodes is an interval \([t,t+QL)\)
with common L. Discard those whose enlargement by L on
the left and \(3L\) on the right would cross a lap end.
This loses at most a constant number. Keep every other
remaining node to make even the enlarged windows disjoint.
There are \(U\ge 2^{\epsilon n/2}/3\) windows. Each of its
marked descendants supplies a fresh slot, using \(h=2L\).
Use only these descendants when choosing fresh slots,
so that the mark falls within the first L ticks.

Use dictionaries with all offsets from \(-Q\) through Q
at every slot, edge and orientation. These fit in the
enlarged windows and \(J\le 2(n+1)Q(2Q+1)\). Take \(B=Q^5\).
For small enough \(\beta>0\),
\[
            \binom{n+2b}{2b}\le Q,\qquad A\le G^{1/2}
\]
for large n, by \(\log_2\binom{n+2b}{2b}=O(b\log_2(2n/b))\).
Bound (2) is at most \(\operatorname{poly}(n)Q^{22}<U/2\).
Bound (3) is at least \(Q^4/(6bA)\) for large n. In each
retained window choose every third kept slot in increasing
order to make the W-tick observations disjoint, since
\(W\le3L\). This leaves at least \(G/(3A)\) slots per
window. Both counts are exponential, proving the theorem.

## The linear time case

Suppose \(k\le Cn\) for any fixed C, retaining the hypothesis
of the theorem. We can now use disjoint windows of length
\(W=k+n+1\), one fresh slot at the start of each. We get
\(2^{cn}\) windows, with the same alternatives for a contiguous
interval of b edges, on which **every chosen reading** has
edit distance greater than cn from **every reading** on
every other window. Here c and \(\beta\) can depend on C
and \(\epsilon\).

Take the first occurrences as before. Discard those too
near the end and choose disjoint W-tick windows greedily,
losing at most W starts per choice. This gives
\(U\ge2^{\epsilon n/2}\) for large n. Apply the one-slot
estimate with \(h=k\) and slot count one, so use one
in place of Q in (3). Use \(B=2^{\epsilon n/32}\).
Put into each dictionary all length-W words within edit
distance \(d=\lfloor\delta n\rfloor\) of any of its
\(2(n+1)\) readings. Then
\[
           J\le 2(n+1)\sum_{i=0}^d\binom Wi^2 2^i .
\]
Indeed an alignment of cost at most d preserves a common
subsequence missing at most d positions on either side.
Choose the two sets of omitted positions and supply the
new bits. Thus \(J\le B\) for small enough \(\delta>0\).
Choose \(\beta\) with \(\binom{n+2b}{2b}\le B,\ A\le\sqrt B\).
Then (2) costs at most \(\operatorname{poly}(n) B^7<U/2\),
and (3) gives at least \(B/(6bA)\) windows for large n.
All claims follow on reducing c.

One can also take \(k=2^{o(n)}\). The same proof gives
distance greater than
\[
              \left\lfloor\frac{\delta n}
                      {\log_2(2+k/n)}\right\rfloor .
\]
Indeed the logarithm of the dictionary bound for this d
is \(O(\log n+d\log_2(2W/d))\), at most \(\epsilon n/32\)
for small enough \(\delta\) and large n. Now a single
chosen edge already has exponential factor ratio, since
its W-words are distinct and W is subexponential.
Reversing a reflected word and discarding the possible
window starting at zero suffices for nonwrapping M.

## A stationary limit of packed windows

Suppose \(k\le Cn\) and the hypothesis persists along a
subsequence. There is a jointly space and time stationary
law on infinite inverse trajectories obtained by sampling
actual packed windows, with mean occupancy at most one
and **positive entropy rate on one plain collision bit**.
For even widths the law retains the alternating pair
constraints, with a choice of parity phase.

Keep at least half the b edges with common direction.
If necessary reflect the windows to make the direction M.
Uniformly choose a retained window, an edge i among
\(1,\ldots,n\) and an offset in \([0,W)\), independently.
Center the infinite space-time history at that edge and
offset, extending the lap periodically and the row by
zeros. This is a trajectory of the infinite inverse rule.
The head has empty left exterior and the terminal pile
is at most one, so both boundary fluxes vanish.

Along a further subsequence these laws converge on every
finite collection of coordinates. Indeed the expected
occupancy at any fixed displacement is at most one by
the uniform spatial average. Truncating at large values
therefore loses arbitrarily little probability on any
fixed finite set. Take a diagonal subsequence of the
finite probabilities. The consistent limit has the same
mean bound by truncation, and the local update passes to
the limit. Moving the origin by one in either axis changes
the sampling law by at most \(1/n\) or \(1/W\) in total
variation, so the limit is stationary. At even widths keep
the phase bit for the [alternating sectors](support-alphabet.md#two-ticks-at-even-width)
when taking the limit. Every fixed finite set is inside
the physical row with probability tending to one.

For a fixed i let \(H_i\) be the entropy in bits of its
whole W-word over the random windows before shifting by
the random offset. At each retained edge \(H_i\ge cn\).
For a fixed positive m, divide the W-word into m-blocks
starting in any fixed residue modulo m, and two fragments
of total length at most \(2m\), taking \(W>2m\). By
subadditivity, the sum of the block entropies is at least
\(H_i-2m\). Sum over the m residues. Concavity of entropy
under mixing over offsets and edges shows that the
sampled m-word at the origin has entropy at least
\[
           \frac{m}{W}\left(\frac1n\sum_i H_i-2m\right).
\]
The alphabet is binary, so the bound passes to the limit
for every m. The limiting entropy per tick is at least
\(c\beta/(2(C+1))>0\).

Thus proving zero time entropy for **every** such limit
would rule out exponential growth at any linear length.
Sampling the windows can bias the time distribution on
the lap. No spatial ergodicity is asserted. The
[critical shift](critical-shift.md) shows why the mean
density alone cannot exclude this conclusion. Longer
windows would still need a separate bound.

## Finite checks

The [tests](test_rank_spread_code.py) use literal inverse
laps obtained by reversing the reference sweeps. They check
the data behind (1) at all pairs of exterior cuts for
widths 2 through 17 and \(h=1,3,n\), including arbitrary
starts. Two additional checks use the maximizing sites
and lengths from the [pair measurements](rank-local-pairs.md#measuring-the-remaining-parameter).

* At width 29 take \(j=22,\ k=14\) and windows of length
  44 starting at 59, 123, 452, 500 and 948. The minimum
  edit distance from an M reading on edges 19 through 22
  to any reading on a different window is four. The test
  minimizes over both orientations of every comparison edge.
* At width 31 use \(j=23,\ k=22,\ Q=6,\ L=324\).
  Take the 35 consecutive windows of length 3,240 starting
  at zero. Of these, 27 have a marked slot and 13 have two
  disjoint marked slots. Use M on edges 24 through 29.
  Compare against all slots in the other 34 windows even
  if they lack a marked slot, including all displacements
  from \(-6\) to 6 and both orientations.

The finite choices of Q and distances are examples of the
observation tests. The asymptotic estimates do not require
these values at these widths.

    uv run --frozen pytest -q test_rank_spread_code.py
