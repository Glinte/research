# Looking past periodic stretches in the short peak test

The [ordinary short peak counter](rank-peak-bits.md) groups short
peaks of one particle Y by height, duration and the R preceding
positions of Y. At width 50 and \(R=200\) the only ambiguous key
with all three outcomes has 1,723 occurrences. They form 26 chains
of adjacent repeats of the same four positions.

Two changes help. First, the original counter admits a bound by the
number of times we must change which outcome we predict to be absent.
Second, the [modified counter](rank_peak_context.py) can use common
information far before the radius-R window by skipping repetitions.
For this example the modification removes the remaining ambiguity
with 137 additional keys. Growth of the underlying position histories
and ambiguity across widths remains open.

## Counting changes of prediction

Use the [three indicators](rank-peak-bits.md#the-three-outcomes)
on each key's own list in chronological order. A indicates a blocked
J stay, B a free stay with a split, and C a free stay without one.
They satisfy \(A+B+C=1\). The counter checks them on separate
compressed words and needs a work bound for C. The cost of the
other two already follows from W, the position factor ratio of
adjacent pairs or, at even widths, individual even ranks.

Fix \(Q\ge1\). Divide each nonempty list into pieces, on each of
which at least one of A, B and C has period at most Q. Let K be the
maximum number of pieces needed by any key, taking at least one.
Then the original counter takes deterministic bit work
\[
                        \operatorname{poly}(n,R,W,Q,K).
\]
No partition or period is input to the counter.

Indeed, let \(d_V(k)\) count length-k factors without wrapping.
In one piece where A is periodic, a factor of C is determined by the
phase of A and a factor of B. Interchanging A and B works too. If
C itself is periodic it has at most Q factors there. At most \(k-1\)
starts cross each boundary, so
\[
 d_C(k)\le KQ\big(1+d_A(k)+d_B(k)\big)+(K-1)(k-1).
\]
The bounds on the projected A and B histories in the
[peak proof](rank-peak-bits.md#discovery-and-costs) now suffice.

At \(Q=1\) every piece omits one of the three outcomes. Greedily
take a longest such prefix, cut and repeat. This is optimal since
moving the first boundary of an optimal partition to the right as
far as allowed only shortens or removes later pieces. With m
occurrences of the rarest outcome, cutting around each occurrence
shows \(K\le2m+1\) on this list. K can stay small when all three
counts are large.

## The split indicator on two short oscillations

Write \(X,Y,Z\) for the ranks \(i,i+1,i+2\), and h for the height
of a peak. Consider successive peaks of duration two, each with
one stay. Use the first time at height h as time zero. We give
two local conditions that force the same B on both peaks. They
allow grouping arbitrarily many repetitions into one piece for
\(Q=1\).

* At either parity let Y at times 0 through 3 be
  \(h,h,h-1,h\). Then \(Z(3)=Z(0)\).
* At even width with Z even let Y at times 0 through 4 be
  \(h,h,h-1,h-1,h\). Then \(Z(4)=Z(0)\).

In either case B is the test \(Z>h\) at the peak start.
Use the [rank gate](rank-history.md#result), which compares the old
position of a rank with the new position of its predecessor.

For the first identity \(Z(2)>h-1\) is necessary for the rise of
Y at time 3. Thus \(Z(1)\ne h\), as that would force
\(Z(2)=h-1\). If \(Z(0)=h\), it follows that \(Z(1)=h+1\).
Z stays at \(h+1\) at time 2 and drops to h at time 3.
The case \(Z(0)=h+1\) is excluded since it forces \(Z(1)=h\).
At \(Z(0)\ge h+2\) it stays throughout.

For the second identity use the
[even pair property](native-arch.md#1-one-walk-for-each-pair-of-particles).
The gap \(Z-Y\) is at most one, and Z cannot make a free stay.
Thus \(Z(1)=h\) since any larger value would force a free stay
on the descent of Y. Then \(Z(2)=h-1\) and \(Z(3)=h\), the
latter forced by the next rise of Y. If Z is last, both \(Z(0)\)
and \(Z(4)\) are \(h+1\), since a stay at h would be impossible.
Otherwise let T be its follower.

* If \(Z(0)=h\), then \(T(0)=h\) for Z to stay. We must have
  \(T(1)=h+1\), since a tie would persist through the left move
  of Z and prevent its right move at time 3. Then \(T(2)=h+1\)
  and \(T(3)=h\), forcing \(Z(4)=h\).
* If \(Z(0)=h+1\), then \(T(0)\ge h+2\), since a tie would
  persist through both left moves of Z and again prevent its
  right move. T stays at its original site through time 3.
  Thus \(Z(4)=h+1\).

## The extra history

Choose \(1\le q\le R\) and \(L\ge1\). Before the peak starts at s,
keep the last L outputs of the filter
\[
      \text{emit }Y(t)\quad\text{if }t<q\text{ or }Y(t)\ne Y(t-q),
      \qquad 0\le t<s .
\]
Add this word to the ordinary key. The filter keeps earlier
distinguishing information throughout a period-q stretch, however
long. Both adjacent pairs read it without communicating. The
implementation updates it at the end of a constant run, since the
only possible emissions are in its first q positions. The radius-R
suffix and run length capped at \(\max(n,R)\) suffice.

**Bound.** On the refined keys, let D be the largest factor ratio
of a C list, bounded below by one. Counting takes
\(\operatorname{poly}(n,R,L,W,D)\) bit work. As before D may be
replaced by \(Q,K\) for the refined lists. All costs include finding
the histories.

To see why there are few possible extra words, form the sequence
of windows of Y of length \(q+1\) ending at successive positions,
using padding on the left. Each length-k factor comes from a
length-\((k+q)\) factor of Y or one of at most q boundary starts.
Its ratio is therefore polynomial in W and q. By the
[phrase bound](local-history.md#4-bounding-the-number-of-phrases)
there exists a concatenation grammar of polynomial size in
\(n,W,q\). Apply the filter to its letters, dropping empty
outputs. If the grammar has g rules, the resulting word has
at most \(gL\) length-L factors by crossing rule seams, and
at most L shorter initial prefixes. This bounds all actually
occurring extra words. One extra word on each side of an
adjacent pair thus multiplies the number of initial summaries
by only a polynomial. The rest of the [verification and
discovery](rank-peak-bits.md#verifying-a-proposed-interval)
is unchanged.

The same proof allows any fixed number of filters that select
a letter or emit nothing from each bounded window of Y, with
polynomial evaluation cost. This does not imply a polynomial
bound for keeping an unbounded number of independent filters.

## Measurements

Use \(q=3\) for odd widths and \(q=4\) for even, with \(L=8\).
M sums the counts of the least frequent outcomes over keys.
An absent outcome contributes zero.

| n | M at R=n, original | M at R=n, refined | Keys at R=4n, original | Keys at R=4n, refined | M at R=4n, original | M at R=4n, refined |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 0 | 0 | 240 | 240 | 0 | 0 |
| 26 | 0 | 0 | 900 | 900 | 0 | 0 |
| 31 | 22 | 0 | 77,250 | 77,331 | 20 | 0 |
| 34 | 0 | 0 | 2,415 | 2,415 | 0 | 0 |
| 35 | 8 | 0 | 160,573 | 160,656 | 0 | 0 |
| 36 | 3 | 3 | 10,896 | 10,898 | 0 | 0 |
| 42 | 50 | 18 | 156,455 | 156,487 | 16 | 0 |
| 50 | 169 | 13 | 342,156 | 342,293 | 88 | 0 |

For each original nonzero M at \(R=4n\), exactly one key has
all three outcomes. The following counts are on that key.
Chains break whenever the next peak is not the specified three-
or four-step continuation. K uses \(Q=1\).

| n | i | h | Peaks | Chains | K |
|---:|---:|---:|---:|---:|---:|
| 31 | 19 | 18 | 872 | 8 | 3 |
| 42 | 20 | 18 | 572 | 8 | 3 |
| 50 | 20 | 18 | 1,723 | 26 | 5 |

    python3 rank_peak_context.py 16 26 31 34 35 36 42 50
    python3 -m unittest test_rank_peak_context

The [tests](test_rank_peak_context.py) compare the online filter
with direct histories, check counts, enumerate the local moves
for both oscillations and verify the width-31 measurements.
The census reads literal laps. The bounds apply to the learner
starting from the width alone at any specified parameter choice.
