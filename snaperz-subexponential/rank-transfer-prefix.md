# Keep the entire prefix until a head is used directly

Use the [finite rectangles](rank-transfer-windows.md), including
the choice of an empty site e on the right of a selected source.
There is no need to resume a transfer at e. For a fixed time
window, **all** the sites to its right can be handled directly
until an unselected source is encountered. This permits much
larger keys for the prediction problem.

In particular, when every long source is selected, at site i
allow both endpoint predictors to use the **entire row strictly
before i** on their respective context windows. They can also
use any Q-state deterministic scan of the local head, started
independently in each rectangle. The bound from n alone is
\[
                    \operatorname{poly}(n,R,A,Q,1+E)
\]
for the period, midpoint bit and pulse count. A and E are the
head ratio and number of distinct exempted local endpoint rows
of the finite-rectangle theorem, using the augmented predictors
below. No subexponential growth bound for A or E is known.
Selecting every long source is always possible by taking e
equal to the local width. It can demand much more of a
predictor, because both visible ends now have to identify
actual rows of the selected child.

## A more general rule allowing unselected sources

Keep the same rectangles, occupancies \(x_i\), observations
\(W_i=(x_i,s_{i+1})\), source intervals J, tuples \(M_i\)
and clearing rule as in [the finite bound](rank-transfer-windows.md#observations-and-exceptions).
Write \(H_i=\sum_{a=0}^i x_a,\ H_{-1}=0\).
At each time t look back in space from i to the last site
\(r\le i\) where an unselected long source in this rectangle
contains \([t-R,t+R]\). Use r equal to zero when there is no
such site. Put \(b=H_{r-1}\)
and form the letter
\[
             V_i=\big(b,\pi_b C(t),(W_a,M_a)_{r\le a\le i}\big).
\]
Here C is a clock common to all sites of this rectangle.
Take it constant if desired. Use the
[augmented keys](rank-transfer-phase.md#the-augmented-keys)
with these letters. Thus short sources can see the interior as
well as the two outside contexts, and a long source can see
the first or last \(R+1\) observations inside in addition to
the outside context at that end. As in the finite bound, only
tests with the requisite outside contexts present are required.
Long ends can be exempted independently. Equal keys are compared
across rectangles of the same width at the same local site.

The clock has projections \(\pi_b\) for \(0\le b\le n\),
with \(\pi_0\) the identity and \(\pi_c\) determined by
\(\pi_b\) whenever \(c\ge b\). Two conditions suffice, pooling
over rectangles of fixed width.

* For each head word on an interval, the number of different
  C words above it is at most Q.
* At any unselected source at r, \(H_{r-1}\) is constant by
  zero flux. For fixed r, fixed \(b=H_{r-1}\) and each fixed
  word of \(W_r\) on a subinterval of the source, there are at
  most Q possible words of \(\pi_b C\) there.

At the cyclic root permit one seam in the clock, requiring
these tests only on intervals avoiding the seam. For instance
use \(t\bmod q\) from time zero with \(Q=q\).
At finite rectangles one may initialize an arbitrary state of
a fixed Q-state scanner of the local head. For the second test
the [projected update rule](rank-transfer-phase.md#the-augmented-keys)
suffices since \(x_0\le H_{r-1}\). If all long sources are
selected the second test is vacuous. In particular clocks
can encode counts of arbitrary local head events modulo q,
with independently chosen offsets in each finite rectangle.

### Duration from just one visible end

When every long source is selected, either key of a source
with both exterior contexts present determines the exact
duration, however long. In fact the prefix strictly before i
at its first tick determines the prefix at the last tick
and conversely. The prefix evolves by its closed inverse sweep
while its terminal is empty. Starting at the first tick of 01,
the right site i stays positive up to and including the tick
when the terminal becomes positive. Thus the first positive
terminal gives precisely the exclusive end.

To run backwards, use the internal ordinary sweep until its
last site would become positive before the gate to site i.
While that intermediate site is zero, the gate does nothing
and the 01 persists. When it first becomes positive, the
preceding state cannot be 01. Indeed a gate with positive
left input and positive right input emits a positive left
output. This locates the start from the last tick. Both
arguments use the availability of the exterior time neighbors
and do not assert that a clipped interval has the same length.

## Proof by skipping empty columns

Use \(h=n+3R+2,\ L=k+2nh\) and windows
\[
               I_i=[t-(j-i)h,t+k+(j-i)h)
\]
for a target word \(W_j[t,t+k)\). As in the finite proof,
require \(I_0\) available. Denote by \(I_i^+\) the interval
with R extra ticks on both sides. At the root charge at most
L starts for the seam in \(I_0\). The initial number of
\(V_0\) words on \(I_0\) is at most \(Q A L\).

Suppose site i is empty throughout \(I_i^+\). The next
support is then constant on that entire interval, since on
each transition between observations the left site is empty.
Consequently all sites through j remain empty throughout the
interval, up to the first positive column if there is one.
In the all-empty case the target has just two possible
constant words, since its right support is constant too.

Otherwise take that first positive column a. It lies in a
long source containing \(I_i^+\), hence also \(I_a^+\).
Apply the following procedure to this source. Apply it as
well if \(I_i^+\) itself lies in a single source, taking
\(a=i\).

* On an unselected source, start again with \(V_a\) on
  \(I_a\). The retained list begins at a throughout, and
  \(M_a\) is empty. The constant b, the \(W_a\) word and
  its projected clock give at most \((n+1)Q A L\) words
  **in total** at a, regardless of earlier skipped columns.
* On a selected source with \(j<e\), stop at the child.
  Its required first interval is exactly \(I_a\), available
  by containment in the source. Its clock and letters are
  defined afresh. Only the actual k target letters are
  needed in the child pool.
* On a selected source with \(e\le j\), site e is empty
  throughout \(I_a^+\), so start the empty-column argument
  again at e with \(I_e^+\). The site index strictly
  increases. **No word at e is carried forward.**

This uses actual occurrences, so it requires no prediction
of which bypass to take. Count all the resulting direct
targets, child targets and unselected restarts by union.

For every ordinary step \(I_i^+=[u-R,v+R)\) contains a
positive tick and is not wholly in a source. The
[extended reconstruction](rank-transfer-phase.md#why-the-clock-cost-is-paid-only-once)
therefore gives \(W_i\) and \(M_i\) on \(I_i\) from the
preceding \(V_{i-1}\) word, outside exempted cases.
In particular a long source meeting \([u-R-n,v+R)\) has
an endpoint in that interval with its entire key visible
inside \(I_{i-1}\). This holds in clipped rectangles by the
available padding. The prediction says whether that source
is selected. The centered \(2R+1\) test uses the known
supports of \(i-1,i\). At each tick requiring a reset,
compute \(H_{i-1}\) from the incoming b and the retained
occupancies. Project the clock to \(H_{i-1}\), which is at
least b, and restart the list at i. Otherwise append to the
incoming list. This is a deterministic transfer.

Every charged endpoint lies within \(L+n+2R\) ticks of t.
Its local row and offset determine the actual target by
isolation, even when the clock or other choices differ.
Hence at most \((2L+2n+4R+1)E\) target words per ordinary
step need this charge.

For each width and target pair \((m,j)\) the number of
outputs avoiding a child stop is thus at most
\[
       L+Q A L+2+
       j\big((n+1)Q A L+(2L+2n+4R+1)E\big).
\]
Sum once over the pairs by the [target union](rank-transfer-union.md).
After division by k all the required factor ratios are
polynomial in the stated parameters, giving the result by
the [site algorithm](local-history.md).

## Compatibility with individual profile bounds

The [opening key argument](rank-transfer-seeds.md) can still
charge ordinary factors of the preceding site when Q is
subexponential. In its notation, take the auxiliary scale S
at least \(n+3R+2\). Apply the transfer above only to its
chosen factors. Every new head used in a restart or descent
still lies to the left of the opening and throughout its
target window, so the mass drop is unchanged. The coefficient
in the resulting recurrence for the number of opening keys
acquires a factor Q. Thus if the individual profile bound
and opening ambiguity B are subexponential, include Q next to
B in choosing the scale. This preserves the subexponential
conclusion under the remaining hypotheses there.

For example if the original packed entry key uses only the
preceding R ordinary letters and the clock state at the
first tick, then \(B\le Q\) for clocks with at most Q states.
Each of these states fixes a common profile prefix through
the shorter source length. A prediction using the full
prefix may require a separate bound on B.

**No selections.** In this case even the full augmented keys
above suffice with only an individual profile bound. Replace
the opening key in the proof there by
\(V_{i-1}[t-R,t+R+1)\). For nonexempted openings this sets
the ambiguity to one by definition. Count the same S shifts
of each length-\(3S\) factor, now on \(V_{i-1}\), recovering
the shift and key from its projection to \(W_{i-1}\) and
the indicated augmented subword. All these subwords fit since
\(S\ge n+3R+2\).

The only issue is keeping the augmentation in the **target**
factor. There is no child stop. Every chosen target includes
\(t-1\), when site \(i-1\) is positive. Consequently the
all-empty outcome in the skipping argument never occurs.
Every skip reaches an unselected restart at or before that
target site, retaining exactly the required augmented letters.
At an exemption the local row is the entire packed-orbit row,
so the endpoint time is unique modulo the lap and every offset
still gives at most one augmented target. The remaining steps
already produce the actual V words. The mass argument applies
unchanged to the restart windows. This proves the claimed
individual-profile version without a separate ambiguity
assumption when no source selects a child.

The [tests](rank_transfer_prefix_tests.py) check both autonomous
endpoint transitions on every Catalan row through width nine
and the empty-column argument on five-tick windows through
width eight.

    python3 -m unittest rank_transfer_prefix_tests rank_transfer_windows_tests
