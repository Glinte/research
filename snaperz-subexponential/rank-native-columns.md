# A time record inside twenty low native cuts

Use [heights](rank-native-height.md) \(H_i\) immediately before
site i and the alternating native sector. Keep a common height
origin in time. Number 20 consecutive cuts from 0 to 19.
Take **any** interval of consecutive rows on which the heights
of these cuts lie in one interval of five integers.

**Theorem.** The time record of cut **16** splits into at most
**214 consecutive words**, each of period 10 or 12. Here the
record is the integer height itself. The theorem permits arbitrary
exterior data, throughout the interval, and requires neither
wall to be fixed. The same conclusion holds when reversing the
rows. A finite word has period p if letters p apart agree,
including vacuous agreement for short words.

This controls a single cut at all lengths, including exponentially
long windows. The [earlier rectangle bound](rank-native-height.md)
controls many cuts with only 28 rows of initial height data.

## Certificate

Subtract the minimum height of the rectangle. As in the
[height rule](rank-native-height.md#proof-by-a-finite-graph),
for three neighboring heights \(a,b,c\) use the update
\[
  J(a,b,c)=\begin{cases}
       b & a=b+1,\\
       a & a\ne b+1,\ b=c+1,\\
       b+1 &\text{otherwise.}
  \end{cases}
\]
Let q be the parity of the middle cut plus the inverse time,
including the choice of phase. The two occupancies
\(x=1+b-a,\ y=1+c-b\) must be nonnegative and, for \(q=0\),
of the form \((0,\text{even})\) or \((\text{odd},\text{odd})\).

Build a sequence of graphs of **time** paths. Initially
a vertex carries \((q,a,b)\) for cuts 0,1 with q at 1.
Use all pairs with legal slope and \(x=0\) or x odd if
\(q=0\). Connect all consecutive pairs that flip q and
increase neither height by more than one. This includes
every actual history on the first two cuts.

If the graph ends at cut j, extend a vertex u labelled
\((q,a,b)\) by a new height c to its right. Test the two
occupancies above and give \((u,c)\) the new label
\((1-q,b,c)\). Include
\[
               (u,c)\longrightarrow(v,d)
\]
if the old graph has \(u\to v\) and the old rightmost
height at v is \(J(a,b,c)\). When extending from cut 16
to cut 17 copy b into an extra field on the new vertex
and preserve this field on every further spatial extension.
This records height 16 at the corresponding tick.

An actual time path lifts to this graph by supplying
the next column of the rectangle, even at the last tick
where no further update needs checking. To bound the
number of pieces for such a path perform the following
steps after every extension.

1. Split the time path on crossing between strongly
   connected components. Their graph is acyclic. A
   singleton has no loop by parity and costs one piece.
2. Within each nonsingleton component repeatedly refine
   vertex classes by the full label and the set of
   successor classes inside the component. Merge equal
   classes on stabilization. Check that the labels and
   projected successor sets agree on every class. Every
   internal path projects to a path preserving all fields.
3. For each projected graph recurse at spatial position
   \(j+1\). At position 19 check directly that for one
   of \(p=12,10\), the stored height agrees at the ends
   of **every** p-step path. This costs one piece. On
   returning from recursion take the maximum sum of the
   component costs along a path in the acyclic graph.

This is an upper bound by induction. Splitting a time
path just discards some update constraints across the
seams. No converse lifting or uniqueness assumption on
the projected graphs is needed.

The [program](rank_native_columns.py) considers 218
distinct graph and position pairs including the initial
one, with 50,601 vertices across their extensions.
At position 19, 22 graph tests pass with 12 and the
remaining six pass with 10. The weighted path calculation
gives 214 at the initial pair.

    python3 rank_native_columns.py
    python3 -m unittest test_rank_native_columns

Run with assertions enabled.

## Consequence for native stationary laws

For the unmarked collision bit at cut 16, let h denote its
entropy rate in bits per tick. For \(K\ge1\), let \(p_K\)
be the probability that the height range across these
20 cuts and rows \(0,\ldots,K\) is at least five.
The process on occupancies and phase is jointly stationary.
The heights only need to be relative, using the given
increments to recover the range. Then
\[
      h\ \le\ p_K+
          \frac{1+214(14+\lceil\log_2(K+2)\rceil)}{K}.
\]

Indeed the collision bit is the indicator of a strict
height increase. Send a mode bit. In the high-range
case send the K bits literally. Otherwise specify the
214 piece lengths including zero padding, one choice
of period per piece, 12 comparison bits per piece for
its internal periodic record and one bit for each seam,
padding unused fields. This is a prefix-free description.
Its expected length therefore bounds the word entropy
from above, while Kh bounds it from below.

In particular, if \(h>0\), there is at least \(h/2\)
probability of a range of five or more in these 20 cuts
within \(O(h^{-1}\log(2/h))\) ticks. The height range
uses both space and time. The
[one-sided test](rank-native-excess-scale.md) instead
looks at excess within a single row.
