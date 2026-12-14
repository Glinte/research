# Separating a wait list from the first-hit history

In the [prediction bound](rank-flux-erasure.md) we can
erase W from **every** first hit if we can separately
bound a list of wait lengths. The list needs one bit
on ordinary episodes. Even at odd widths it need not
contain the lengths of any silent waits.

The [subsequence theorem](rank-wait-subsequence.md)
further reduces this list to unmarked waits on Q
episodes, or one bit for each positive retained wait
alongside its length. The [prefix code proof](rank-wait-positive.md)
removes the last bit too.

## Two inputs

Take the packed lap in inverse time and use the
[notation for first hits](rank-flux-erasure.md#a-score-using-waits-and-two-length-tests).
The first a ticks of an occupied episode precede its b
left hits. The episode starts with h particles. Set
\(P=[a>0]\), let V indicate visibility and write
\(Q=V[a+b>1],\ W=V[a+h>1]\).

At each site except the head take two separate words.

1. In the incoming collision mask A label the first hit
   of each run with \((P,Q)\).
2. On the episode list **omit every silent wait**, meaning
   every episode with \(P=1,\ Q=0\). For each remaining
   episode write its initial wait a. At \(a=0\) include
   the bit \([b>1]\).

The second word is exactly \((a,Q)\) on the retained list,
since all positive waits left in it have Q one. Lengths
are letters. Let D be the largest number of distinct
nonwrapping length-k factors divided by k over these
words and all positive k, with minimum one.

**Theorem.** D and [the prediction score F](rank-flux-erasure.md)
are polynomially bounded in each other and n. In particular
the four predictions are small under this condition.
At even widths the first word reduces to plain A by
[parity](rank-single-even.md#what-c-alone-gives), and
there are no silent waits.

The bound on D from F follows immediately by projecting
the full episode word supplied by the prediction theorem
and filtering. In the opposite direction call a grammar
small if its size is polynomial in n and D. The proof
uses the [factor bounds](local-history.md#4-bounding-the-number-of-phrases)
and the [operations on lists](rank-multiple.md#three-readings)
as in the prediction theorem.

## A third reading on a shorter clock

We will use the following step twice. Use an episode list
with incoming zero lengths R, including the cyclic preceding
gap at its first run. Assume that \(R>a\) and that each
non-Q episode consists of exactly one hit after its a
ticks. This allows either the original list or the list
after deleting silent waits and adding all their ticks
to the surrounding empty gaps. Suppose the following
two words are small separately.
\[
                   (R,a,Q),\qquad (R,a,W).
\]
Also use the outgoing mask C with P marks from the
site on the right, taking all zeros at the exterior.

**Claim.** The joint word \((R,a,Q,W)\) is small.

Replace every Q interval by one tick, its drop. Count
time from the preceding episode end up to and including
the current end. Its new length is
\[
                        R+1-aQ=R+1-aW .
\]
Indeed Q episodes retain only their empty gap and one
tick. Non-Q episodes keep all \(R+1\) ticks. Equality
uses \(Q=W\) at positive a. Thus either reading can
expand the new clock separately, with binary doubling.

Use the [three-reading lemma](rank-local-pairs.md#a-lemma-on-three-compressed-readings)
on this clock. Put K equal to \((R,a)\) at each episode
end and a blank elsewhere. Put J equal to Q at those
ends and zero elsewhere. The two assumed readings supply
\((K,J)\) and \((K,W)\), also zero-padding W.

The third reading comes from C. As in the
[visible summaries](rank-flux-erasure.md#keep-the-visible-episodes-first),
C grouped across single zeros gives one group per Q
episode, with m its true duration, u its initial right
support, and Z the preceding gap from the previous Q
end to this birth. Thus the new distance between those
two Q ends is exactly \(Z+1\). This gives J together
with the bit u at its ones, and zero otherwise.

Given K and J with either auxiliary input we can read W.
From the second input this is direct. From the third,
at any episode with \(a>0\) use Q. At an ordinary
episode use u at the following end if that end has Q
one, and zero otherwise. This is correct because
\(W=T\) on an ordinary episode and T persists until the
next episode. Removing a silent wait preserves this
persistence as that entire wait has zero right support.
An interval needs only one boundary bit for its final
episode end. The lemma gives a small joint grammar,
which we filter at the K letters. If there are no Q
intervals, W is zero throughout by reflection.

## Obtain the two inputs to the claim

Delete only the silent waits. Keep their counts N in
the resulting gaps. Let R denote the incoming zero
length on this reduced list. The first marked word gives
\((R,b,P,Q,N)\) there. [Reflection](rank-gap-odd.md#an-erased-clock)
preserves these deletions and gives \((J,h,P,W)\) in
the other direction with N shifted by one, where
\(J_i=a_i+e_{i+1}\) and \(e_i=R_i-a_i\) is the new
empty length.

Use the [addition theorem](additive-history.md) on
\[
                       R_i-J_{i-1}=a_i-a_{i-1}.
\]
The right side comes from the second input word. Retain
Q on it and the forward reading by opposite extra
coordinates. Retain N on both mask readings. Integrating
the a differences from a true initial value uses only
the distinct letters of the wait list as states. This
gives \((R,a,Q,N)\). Repeating with the reversed second
word, which supplies \((a,W)\), gives \((R,a,W,N)\).
Use the claim with N included in K to obtain
\((R,a,Q,W,N)\) on the reduced list.

## Restoring the unreduced clock

The last result already gives both visible summaries
of the [prediction theorem](rank-flux-erasure.md#keep-the-visible-episodes-first).
To see this first attach b to the reduced list. On a
Q episode \(m=a+b\). Its predecessor among Q episodes
is followed by a list of non-Q episodes with \(b=1\),
and then this Q. The intervening elapsed time D from
drop to drop, read from the marked A, equals \(Z+m\)
from C. Here D denotes a single distance.

Use the three-reading lemma again, this time on the
list of Q episodes. For each such episode let K be the
ordered list of R, P, Q and N for the record starting
just after the preceding Q and ending at this Q.

* Forward A supplies \((K,D)\).
* The last result supplies K with all a and W in the
  record.
* C supplies D with \(m,Z,u\).

Together with K and D the last input determines all a
and W up to one boundary bit. Indeed K gives
\(G=Z+a\) by summing R and adding one for each intervening
episode, so the final a is \(G-Z\). All internal a vanish.
Recover W from Q and the next u as in the claim,
using one bit of right context. The lemma therefore
attaches a and W to \((K,D)\). Subtracting G from D
gives the final b. Within the record all internal Q
and P are zero, W can be nonzero only just before
the final Q, and b is one there and elsewhere internally.
Thus a slice of the reduced marked A list, edited at
most at the last two positions, expands each record.
If no Q occurs all episodes left are ordinary and
\(b=1\) throughout.

This gives the reduced \((R,a,b,P,Q,W,N)\) list.
Reverse it for the h version, shifting the empty gaps
and counts as before. Delete all remaining silent
episodes, which are ordinary singletons. Counting both
kinds of deletions and summing their times gives the
two visible summaries.

Apply the [shared partition](rank-flux-erasure.md#reinsert-the-silent-episodes)
to restore the actual wait lengths, with one change.
**Keep only P and \(PQ=PW\) as common labels** on the
two receiver readings. The partition and the addition
formulas use only P at the receiver. Rule (3) uses W
at the sender, already supplied by the visible summaries.
Consequently the record names still determine every
R, a and b. On every internal episode P is zero and
\(Q=[b>1]\). At a start with P one we have Q directly
from the shared product. Thus each name determines the
whole first-hit record in the original forward A reading.
Expand by slicing A and attaching a at the first position
only. This gives \((R,a,b,P,Q)\) on the original list,
with its original R.

## Final attachment of W

Project the result to \((R,a,Q)\). Reverse it and
shift the known empty lengths to get \((R,a,W)\).
The claim now applies directly on the original list,
so we have \((R,a,Q,W)\) there.

Apply the record argument once more. This time put
the entire list of \((R,a,P,Q)\) in K and omit N.
All non-Q episodes still have \(b=1\), even if some
have positive a. Thus \((K,D)\) still comes from
the preceding full result. The second input gives
\((K,W)\), and C still gives \((D,u)\). The same
one-bit boundary rule attaches W to \((K,D)\). In
the expansion W at internal non-Q positions can
only be one immediately before the final Q. Use
the full grammar slices with at most two edits as
before. This yields every R, b and first-hit label
together, proving the bound on F.

All bare summaries and both uses of C read only the
original inputs. There is no chain of polynomial
bounds through successive sites.

## What is left if the wait list contains only a

The [positive wait theorem](rank-wait-positive.md)
now settles this case without a shift hypothesis.
The following argument also gives a quantitative
criterion for the direct pairing.

Write \(D_0\) for the same score using the retained a
word with **no** bit on ordinary episodes. As before the
first word is A marked with P and Q. In particular at
even widths these inputs are just plain A and the list
of waits, separately.

We still get \((R,a,N)\) by the addition above and
\((R,Q,N)\) from forward A on the reduced list. The
shorter clock by itself does not complete the argument.
Its episode end positions are given by the successive
lengths \(R+1-a\) and its Q positions separately by
\(Z+1\) from C. We would have to align these two
individually compressed sets, one inside the other.
In particular, knowing where C places its marks need
not tell us cheaply which episode indices they occupy.

There is a sufficient condition using only nearby shifts
of the reduced list. Put \(S=(R,P,N)\) there. Fix an
integer \(L\ge0\). On each dyadic length k call a start i
difficult if **both** of the following hold.

* For some nonzero shift d with \(|d|<k\), the S windows
  \([i-Lk,i+k+Lk)\) and its translate by d both fit
  and agree. The length-k a factors starting at i and
  \(i+d\) differ.
* Such a shift changes the length-k Q factor instead.
  This may be the same shift or a different one.

Let B maximize one and the number of distinct joint
\((a,Q)\) length-k factors having a difficult occurrence,
divided by k, over all sites and dyadic k.

**Shift bound.** The score F is at most
\(\operatorname{poly}(n,D_0,L,B)\). In particular if
one can exclude all difficult starts at a subexponential
scale L, it suffices to bound \(D_0\) subexponentially.
The general growth rates are open.

**Proof.** The two words \((S,a)\) and \((S,Q)\) have
grammars of sizes at most \(g=\operatorname{poly}(n,D_0)\)
by the preceding addition. At length k set aside the
\(O((1+L)k)\) starts where an extra \((1+L)k\)
margin on each side does not fit. On each remaining
occurrence in either grammar descend to the lowest
rule whose span contains the length-k factor with
these margins. Its seam lies strictly inside the
enlarged interval. Record the rule and the bin of
the factor's starting offset in that rule, using bins
of k positions. Each rule has \(O(1+L)\) such bins.
Together the two records give \(O(g^2(1+L)^2)\) groups.

In one group let x and y be the offsets within these
bins on the a and Q readings. Consider any occurrence
at i. If another member has the same x and offset
\(y'\) giving a different Q factor, then \(d=y'-y\)
certifies the second condition. Indeed the Q reading
at i contains both intervals in its rule because the
extra margin covers this shift. Their S projections
agree over the required windows because the other
member used exactly the same x on the a reading.
Similarly a member with the same y and a different
a factor gives the first condition.

Consequently at every nondifficult occurrence either
x fixes the joint factor throughout that row of the
group or y fixes it throughout that column. These
contribute at most \(2k\) distinct factors per group.
All other distinct factors cost at most Bk globally.
This proves the bound at dyadic k. At an intermediate
length use the next power of two and take prefixes,
paying at most that many starts near the end where
extension fails. This proves the claimed bound by
the first theorem.

## Checks

The [scalar checker](rank-flux-erasure-split.py) verifies
the two length formulas on both the full and reduced
lists against C groups, checks the reflected readings
and recovers W using just the next initial support at
Q positions. To test the shift bound it names dyadic
factors by pairs of exact half names, collecting
\(2L+1\) names per S window. In either direction, for
each window and each payload it suffices to remember
the most recent occurrence and the most recent one with
a different payload. This finds every difficult start
without enumerating all its possible shifts.

At scale one no difficult start occurs at any width
from 2 through 36. At scale zero there are two such
starts at width 35 among 812,061 retained episodes.
Take site 29 and episode 15,468 in its reduced list,
both numbered from zero. The following six entries have
N zero throughout.

| Field | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| R | 6 | 3 | 6 | 3 | 6 | 3 |
| a | 1 | 0 | 3 | 0 | 3 | 0 |
| b | 4 | 1 | 2 | 1 | 2 | 2 |
| Q | 1 | 0 | 1 | 0 | 1 | 1 |

The two length-four windows at offsets zero and two
agree in S. Their a factors differ at the first entry
and their Q factors at the last. The conflict disappears
when the required matching margins are added.

    python3 rank-flux-erasure-split.py
