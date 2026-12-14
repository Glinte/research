# An exact counter using only adjacent position histories

The [counter](rank_separation.py) stores a word of position
transitions per pair of neighboring particles. It checks the
interaction of two such words by looking at repetitions of the
**shared particle alone**. This removes the bit predictors of
the [short peak counter](rank-peak-bits.md).

Let p be the packed period. On the first lap use positions at
times \(0,\ldots,p-1\) and number particles from one. Let W
bound the maximum of one and the number of different length-k
substrings divided by k in any adjacent pair of position paths.
At even widths one can use the same statistic on **individual
even ranks** by the [tie test](rank-peak-bits.md#recovering-the-next-particle-from-a-tie-test).

Take three consecutive ranks with paths X, Y, Z and use the
following words at times \(1\le t<p\).
\[
 \begin{split}
 S(t)&=(Y(t-1),Y(t)),\\
 A(t)&=[X(t)=Y(t-1)=Y(t)],\\
 B(t)&=[Y(t)=Y(t-1)<Z(t-1)].
 \end{split}
\]
Join indices t and u whenever their S neighborhoods of inclusive
radius \(L|t-u|\) occur in full and are equal. Take L to be the
least positive integer such that no connected component contains
both marks A and B, on every triple.

**Theorem.** From n alone the deterministic bit work for the
packed period, midpoint bit and physical pulse count is
\(\operatorname{poly}(n,W,L)\). The algorithm does not have to
know L or construct the graphs. Both growth bounds remain open.
The [literal census](rank-alignment-census.md) gives \(L\le2\)
at every tested width, including 43, 52, 56 and 69. Width 42
already rules out a universal bound of one.

    from rank_separation import AlignedRanks
    table = AlignedRanks()
    print(table.packed(26))
    print(table.work, table.verify.scale, table.verify.groups)

## The single forbidden combination

A base letter contains the two positions before and after the
tick at its cut. Offer copies of previously verified letters on
each cut separately. The predicted interval must agree with the
first literal tick. Check that successive letters join, and
that each shared particle has identical transitions on its
two words. At this point the only remaining error is a
simultaneous A and B.

Indeed each letter on the left of Y has already obeyed the
[rank rule](rank-history.md#result) for the gap
\(Y(t-1)-X(t)\). At gap one it moves left, above one it stays,
and at zero it stays or moves right. The letter on the right
of Y ensures every right move has space. A stay at gap zero
requires the right neighbor to be tied, precisely the assertion
that A and B cannot coincide. The fixed first rank and the
last rank without a blocker have their full rules inside their
single pairs. This proves correctness by induction on the
ticks and then on the ranks of each tick. In particular L
exists, since for large enough L all the components are
singletons.

## A conservative check inside an exact one

Use the [alignment procedure](rank-alignment.md) on the two
projections \((S,A),(S,B)\) at each shared rank. Start with
trial scale one. If every check succeeds the interval is valid.
On a rejection split the interval in half and check the left
half first. Stop at a failed singleton, which is an exact
rejection. Otherwise, when both children have succeeded, raise
the trial scale to at least twice its value **when the parent
was entered**, retaining any larger scale from the children.

The procedure is exact even when the current trial scale is
too small. Each fully successful prefix is the actual trajectory
from the given state, since the base words already passed the
continuity check. Hence every interval that rejected and then
passed both halves is genuine. It must have been entered below L.
In fact restricting a word to an interval can only remove
neighborhood edges, and increasing the scale can only remove
more. Thus the trial scale always stays below \(2L\), even
while checking false proposals.

Here is a work bound for this refinement. In the depth-first
tree the failed nodes whose intervals actually contain the
first incorrect tick lie on a single path. All other failures
are on genuine intervals before it. Each such interval spans
a scale increase, either in one child or at its own exit. At
one depth these intervals are disjoint, so there are at most
\(\lceil\log_2 L\rceil\) of them per depth. Including successful
children gives \(O((1+\log L)(1+\log p))\) calls. The proof
also covers a trial without any incorrect tick.

## Construction and readout

Invoke the [ordinary copy predictors](local-history.md) on the
\(n-1\) base words. Use the exact test above and
[binary search for the accepted prefix](level-history.md#finding-the-records).
This charges each round to a phrase, a doubling stage or a
discarded group of candidate sources. The ratio for a base word
is at most \(2W\) since k transitions need \(k+1\) positions.
Thus the number of rounds and the sizes of the developed
grammars are polynomial in n and W. Each interval check uses
only slices of the proposed words and letter projections. The
alignment theorem and the refinement bound include all work
testing them, with \(\log p=O(n)\).

An output with last position zero is precisely a packed return.
It cannot occur in a copy from any earlier part of the lap.
Count the next literal return and for even p read the last
position on the output at \(p/2\) for the midpoint test.
At width one the initial state returns immediately.

At width 26 the counter obtained \(p=4692\), midpoint bit zero
and 4667 pulses. It copied 3740 nonreturning steps and appended
951 steps literally. The work of checking copies
is additional.

    python3 -m unittest test_rank_alignment test_rank_separation

The [counter tests](test_rank_separation.py) cover both parities,
single-letter corruption using real earlier transitions, entire
compressed proposals through width 21 on selected laps, and a
deliberate false rejection that needs refinement.
