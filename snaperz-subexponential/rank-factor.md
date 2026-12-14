# Reading rank excursions from single sites

The [rank counter](rank_history.py) has a version whose individual
histories are short whenever either the [occupancy histories](local-history.md)
or the [four-symbol rank histories](rank-history.md#four-symbols-and-a-comparison-with-the-elapsed-time-criterion)
have short grammars. This compares two approaches to packed counting.
No subexponential growth bound on the new parameter is known.

    from rank_history import RankHistories
    table = RankHistories()
    print(table.packed(19, gaps="split"))
    print(table.work)

Let p be the packed period. A word's ratio is the maximum of one and
its number of distinct length-k factors divided by k over positive k,
without wrapping. Let D be the largest ratio for a single site's inverse
occupancies at times 1 through p−1. Use the first p−1 **forward**
sweeps for rank words. Start with the unmodified ordinary visits of
the four-symbol version. Split each extra word into two projections
of the same length, keeping them on separate clocks as described below.
Write Z for the largest ratio of these individual words, including
ordinary visits, and \(Z_4\) for the corresponding unsplit maximum.

**Theorem.** From n alone the period, midpoint bit and pulse count are
computable in deterministic \(\operatorname{poly}(n,Z)\) bit work, with

\[
        Z \le Z_4, \qquad Z=O(n\log(p+1)D).
\]

The second estimate is linear in D with a factor \(O(n^2)\).
The position visits carrying [only starting gaps and elapsed
times](rank-history.md#removing-all-ending-gaps) also have ratio
polynomial in n and D. Their criterion suffices for the split
version as well.

## Splitting a word

Use one-based ranks, zero-based sites and the
[rank rule](rank-history.md#result). At each rank r and site q
record one ordinary letter on every departure, including stays.
Use the motion U, D, F or J and the gap to rank r+1 on the input,
truncated at two. Give the last rank gap zero.

For two neighboring particles \(X,Y\) of ranks \(r,r+1\), start an
excursion at q when X leaves q by U with positive gap. End on the D
returning X to q. During every tick after the opener through the
closing D, the input positions satisfy \(X<q<Y\). Conversely
these inequalities require an open excursion, by the
[gap and return rules](rank-history.md#checking-the-gap-fields).
The word at q can end during an excursion.

The extra word records each opener and each subsequent tick of
these excursions. Write V for a tick starting at \(X=q-1\)
and B for any deeper tick. Write O for an opener with gap one
and N for an opener with gap at least two. The two projections are

| Original | Depth word | Duration word |
|---|---|---|
| O | N | O |
| N | N | N |
| V | V | V |
| B | B | V |

This immediately gives \(Z\le Z_4\). The [path histories](path-history.md)
also suffice by the [projection to four symbols](rank-history.md#comparing-path-vertices-and-rank-visits).

### Checking both clocks

Use the [four-symbol checks](rank-history.md#four-symbols-and-a-comparison-with-the-elapsed-time-criterion)
with these changes.

1. Take the same number of symbols on both clocks. Compute that
   length from the same three counts as before, namely openers,
   far departures at q−1, and blanks from nested excursions at q−1.
   Check the two words agree on all opener locations by erasing the
   distinction between O and N on one side and V and B on the other.
2. On the depth word check the V/B layout, the first-level motions
   against ordinary departures at q−1 and the deeper runs against
   the nested excursions there. These checks ignore opening type.
   The final V, if any, uses the last required first-level motion,
   which tells whether a terminal V closes its excursion.
3. On the duration word compare the opener types to the indicated
   U moves at q. For each N give the next higher depth check one U
   and then one B per interior letter. For each O compare the wait
   on Y at q+1 using F on the opener and every interior letter except
   a closing letter, which gives U. Every excursion before another
   opener has closed. For the last one use the completion status
   established on the depth word.

These are precisely the original checks on the unique joint word
defined by the aligned projections. The implementation uses the same
compressed scan on the duration word by treating every interior tick
as a depth-one visit. An unfinished final visit gets a dummy following
V, so that it contributes F to an ongoing wait. No joint grammar
is needed. The length calculation, acquisition of both clocks,
discovery and return detection therefore keep the
[polynomial work bound](rank-history.md#compressed-evaluation-and-discovery).
For example at width 19 the implementation uses 591 literal sweeps
and 344 copied ones before the return, giving p=936 and 918 pulses.

## One site for each word

Consider one forward sweep \(x\to y\). For any row v write \(s_q(v)\)
for its support bit and \(M_q(v)=\sum_{a=0}^q v_a\), with
\(M_{-1}=0\) and exterior support zero. The [inverse
flow](site-periods.md#1-no-increase-in-period-from-the-right-support)
at q gives
\[
  M_q(y)=M_q(x)+y_q(1-s_{q+1}(y))-s_q(y).
\]
Thus from the time sequence of \((x_q,s_{q+1}(x))\), including the
endpoint pair, we recover both prefix masses through q by starting
at n. Subtracting the current pile also gives the mass through q−1.

* **Ordinary visits at q.** Emit if
  \(M_{q-1}(x)<r\le M_q(x)\). The motion is U if
  \(r\le M_{q-1}(y)\), D if \(r>M_q(y)\), and otherwise a stay.
  For a stay it is J if \(r>M_{q-1}(y)+1\) and F otherwise, by the
  updated position of the preceding rank. The gap is zero for the
  last rank or \(r<M_q(x)\). In the remaining case it is one for
  \(s_{q+1}(x)=1\) and far otherwise.
* **Duration word at q.** The same ordinary record detects each
  opener and its type. Emit an interior V exactly when
  \(M_q(x)=r\) and \(x_q=0\). These conditions give \(X<q<Y\)
  for \(r<n\).
* **Depth word at q+1.** Emit an interior letter exactly when
  \(M_q(x)=r\) and \(s_{q+1}(x)=0\), for \(r<n\). The letter
  is V for \(x_q>0\) and B otherwise. Emit the common opener
  exactly when
  \[
               M_q(x)<r=M_q(y).
  \]
  Indeed a positive mass increase pulls the whole next pile across
  the cut into q. In gate coordinates the effective pile at q
  must be one, and that pull leaves site q+1 empty. Rank \(M_q(y)\)
  was the last rank in that next pile and hence the unique one
  moving left across this cut with a positive right gap. Conversely
  any such opener forces this pull and this last rank.

Thus each word uses just one site's local observations. At q=0
there is no excursion. There are also none for the last particle,
which has no follower. Crucially, the site that sees the depth
of an excursion need not determine its opening type.

### A factor bound for deleting letters

Suppose a word of length m and ratio A undergoes a letter map
allowing erasures. The result has ratio \(O(A\log(m+1))\) for
\(m\ge1\). To see this, fix k and group witnesses of length-k
output factors by the length of the input segment from the first
retained letter through the last, inclusive. Use dyadic bins
\([h,2h)\). Pad the input at both ends by \(4h\) copies of an
erased sentinel. There are \(O(Ah)\) different input factors of
length \(4h\) with this padding.

Each output factor in this bin is represented by at least h
different pairs consisting of such an input factor and the offset
of the first retained letter in it. Indeed use every offset from h
through \(2h-1\). Each pair identifies one output. In each input
factor at most k offsets in that range can work. With more than k
starts, the k-th retained letter from the earliest would lie
strictly before the last start, giving a span below h. Thus the
number of outputs in the bin is \(O(Ak)\). Sum over the bins.

The inverse occupancy word of site q gives at most four right-support
pair words above any fixed factor by the [endpoint
decoder](local-history-measure.md#how-much-information-does-the-pair-add).
Reverse time and include the root at one end. The resulting pair
word for the forward rows through time p−1 has ratio \(O(D)\).
A factor of k successive ticks with the masses attached needs a
length-\((k+1)\) pair factor and the initial mass through q, with
at most \(n+1\) choices. Its ratio is \(O(nD)\). Every rank word
described above is an erasing letter map of that decorated tick
sequence. This proves the claimed site bound, including the case
of a single isolated observation. Width one has no nonreturning
ticks and is immediate.

## Relation to timing on the ordinary visits

In the version with starting gaps and elapsed times, add an elapsed
field on a return to q after a U from q starting at a positive gap.
To obtain this word from the site histories, first take a grammar
for the decorated ticks above using the [factor to grammar
bound](local-history.md#4-bounding-the-number-of-phrases). For
each rule keep the offsets of the first and last visit to q and
the last visit record. Output the visit list with a zero elapsed
field at its first position. At a concatenation with visits in
both children, the last visit of the left child tells whether
to replace that zero field in the right child by the difference
of the two visit times. Keep also the list without its first
letter for making this edit. All offsets fit in \(O(n)\) bits.
The resulting grammar gives the stated polynomial bound on
the ratio of these timed words.

Conversely, those timed words give small grammars for the two
split words.

* From the visits at q emit each opener with its type, and
  immediately before the return carrying delay d insert \(d-1\)
  interior V letters on the duration clock.
* From the visits at q−1 retain only departures starting far.
  Start a group at the first one and again after each retained D,
  emitting the common opener N. Before each retained visit with
  delay d insert \(d-1\) copies of B on the depth clock. Emit V
  at every retained visit. Indeed a far arrival with positive
  delay can only come from a U starting far, so those B letters
  are exactly the intervening deeper ticks. A U starting at gap
  one would have returned at gap zero. The group consists of
  the depth-one visits of a single excursion from q.

On a full nonreturning prefix at most one final excursion per
clock lacks a return with a recorded delay. Complete the missing
suffix of the duration word with V letters. On the depth word,
an opener may have no following visit yet, or the last U may
have no following return. Supply that one missing opener or
trailing run of B letters when needed. These are grammar-size
bounds, so the lengths of any such single runs can be supplied
in binary. A one-bit state suffices to mark group starts, and
doubling gives powers of letters with \(O(n)\) rules per run
length. This gives a polynomial bound on Z in the timed criterion
and n.

## Checks

    python3 -m unittest test_rank_factor test_rank_history test_rank_path_transfer

The [tests](test_rank_factor.py) check the one-site rules on all
Catalan rows through width nine, compare every prefix through
286 ticks of width 16 to independent ordinary sweeps, corrupt
both kinds of auxiliary words and verify prefixes of \(2^{41}\)
concatenated laps. They also check discovered histories on packed
inputs of both parities.
