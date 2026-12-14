# One letter replays the surrounding prefix marks

In a [single gap](rank-gap-descent.md) I, all the
[first components](rank-gap-visibility.md) for all window lengths
can be encoded by a single ordinary word. Its factor ratio is
**exactly its alphabet size**. Every factor, given its length,
is determined by any one widest letter and the position of that
letter in the factor. The decoding rule is independent of the gap,
its length, the ambient width and the position on the lap.

## Which row to write

Take the first component on I, normalized to start at zero. Use
its own ordinary cycle, aligned with the actual outputs in I.
This is valid because the exterior stays free. The first
component on any subwindow is unchanged. For the full packed lap
this just gives the original cycle.

At each tick t of this two-sided periodic history consider all
prefixes of at least two particles and all intervals ending at t.
A prefix qualifies if its exterior cut, when present, stays free
throughout, and all its internal cuts have contacted by t for
the first time in the interval. Use the **widest** qualifying
prefix and write its last row. If there is none write the
singleton \((0)\). Restrict this word to I, obtaining Z.

Equivalently, for each contact at cut a at t, start immediately
after the preceding contact at a. Take the first component on
that interval if it extends through particle \(a+1\).
The longest possible witness for this particular new contact
contains every shorter one and extending cannot shrink the first
component. Thus the widest candidate over all a gives the letter.
One warmup lap suffices. Cuts with no contacts produce no candidates.

Write \(\sigma\) for the number of different letters on I, and
\(A_I=|\mathcal E(I)|\) as in [gap descent](rank-gap-descent.md).
Then
\[
  \sigma\le A_I+n,\qquad A_I\le (n-1)\sigma .                \tag{1}
\]
Indeed if witnesses had to start inside I, every nonsingleton
letter would be in the set. Extending to the past can change
a letter only at the first contact in I of some cut, at most
\(n-1\) ticks. Conversely every endpoint in the set is a prefix
of the letter at its tick. At the packed root all cuts meet just
before the first output. There are no corrections and particle
two is always in contact, so there \(\sigma\le J_0\).

## The widest row is isolated for the entire factor

Fix any factor on outputs \([u,v]\). Take a widest letter y in
the factor, at t, and write \(w=|y|\). **Cut w, if present, is
free on every output from u to v.**

For \(w>1\) take a witnessing interval ending at t. It includes
all the internal contacts through this prefix and has free right
boundary. If cut w meets before the witness but inside the factor,
take the outputs from u through t. The prefix through \(w+1\) is
connected by t. Its first time of coverage in this interval
gives a letter of width at least \(w+1\), by taking the entire
first component through that tick. If cut w meets later than t,
extend the witness up to the **first** such contact. This again
gives a wider letter in the factor. Both are impossible. For
\(w=1\) any contact at cut one would give a wider letter directly.

It follows that the isolated ordinary orbit of y agrees with the
actual first w particles on the factor and also at \(u-1\).
The extra step uses the [inverse at a free output](rank-gap-descent.md#a-closing-row-recovers-the-preceding-gap).
This already recovers the first component of every subwindow by
taking contacts on the reconstructed rows.

## The earlier contact times agree as well

A letter inside the factor could have a witness beginning much
earlier than u. To recover such a letter we need the last contact
at every cut \(a<w\) as of time \(u-1\). These times agree on
the actual and isolated orbits.

If there is contact at \(u-1\) this is immediate. Otherwise let
q be the common position of particle \(a+1\) there. Going
backwards through free outputs at a, the first a particles
evolve by their isolated inverse and particle \(a+1\) stays at q.
Thus the first backwards tick with particle a at least \(q-1\)
gives the preceding contact on **both** orbits. This test needs
the position of particle \(a+1\) but no later particles. If
there is never such a tick, both pasts give no contact. Equivalently
one can run this argument by induction backwards for any finite
number of ticks.

Now update these contact times together through the factor.
For any contact at \(a<w\), its eligibility depends only on
whether every earlier cut has contacted since its previous
contact. The resulting component through rank w is identical in
the two histories. If eligible, the actual candidate cannot pass
w, by maximality over the factor. No cut at or above w can
produce an eligible candidate. So the letters agree exactly.

In particular the decoder takes **only** y and its offset, runs
the isolated cycle of y with the indicated alignment and reads
its own widest letters. This also handles two different widest
letters of equal width and arbitrarily many laps. The use of
the earlier history is real. At width 13 there are finite gaps
where clipping all witnesses to the gap changes a letter.

## Consequences

Let \(d_Z(k)\) count the distinct k-factors in Z. For every k,
\[
                 C_I(k)\le d_Z(k)\le k\sigma,\qquad
                 \max_k d_Z(k)/k=\sigma .                    \tag{2}
\]
The lower bound uses the subwindow reconstruction above and
equality of ratios follows by taking \(k=1\). The same proof
applies to the **union of factors over any set of gaps**, using
the union alphabet and keeping each factor in a single gap.
The decoder never needs to know which gap supplied a letter.

For example, if the next letter is no wider than the current
one, it must be exactly the next letter computed on the current
letter's own cycle. The analogous rule holds to the left.
A change from this prediction requires a strictly wider letter.
Even an arbitrarily long stretch with no wider letter is forced
in that direction.

Equations (1) and (2) give an ordinary word formulation of the
remaining [merge bound](rank-merge.md). It suffices to bound
the number of different widest letters separately in every gap,
including the root, by \(\exp(o(n))\). Conversely subexponential
J implies the same bound. The proof does not give that estimate.
In particular, extending to a cycle is a proof device and the
merge counter never needs to construct the cycles of all letters.

## Checks

The [literal implementation](rank_gap_word.py) computes the
clipped and two-sided words and replays both marked factors and
their first component rows. The [tests](rank_gap_word_tests.py)
check the isolated rule on all Catalan rows through width seven,
including ties for the widest letter, and check the gap bounds,
corrections and reconstruction on packed gaps through width 19.

    python3 -m unittest rank_gap_word_tests

At width 69, for example, the 1125011 outputs of the packed
lap give 9013 different letters. In any genuine gap the largest
**clipped** alphabet has size 1829, so the two-sided alphabet
there has size at most 1897. The maximum over all gaps including
the root is thus exactly 9013. The corresponding prefix endpoint
counts, using `rank_merge_measure.cpp` with `69 --gaps 1`, are
12205 for the root and at most 2333 for the others.

    from rank_gap_word import word
    from rank_prefix_duration_tests import intervals
    from rank_release_images import Lap
    from rank_window_tests import relative

    lap = Lap(69)
    rows = lap.rows[1:] + lap.rows[:1]
    print(len(set(word(rows))))
    best = 0
    for c, gaps in enumerate(intervals(lap)[1:-1], 1):
        for i, t in gaps:
            if t-i > best:
                w = word([relative(x[c:]) for x in rows[i:t]])
                best = max(best, len(set(w)))
    print(best)
