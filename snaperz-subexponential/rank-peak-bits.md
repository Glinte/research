# Counting with one bit on a short peak

Use the packed start at either parity, particle ranks starting at one
and positions starting at zero. Write \(P_i(t)\) for the position of
rank i and p for the first return. Include times \(0,\ldots,p-1\).
For a word V let its ratio be the maximum of one and
\(d_V(k)/k\) over positive k, with \(d_V(k)\) the number of
distinct contiguous length-k substrings without wrapping.

**Theorem.** Let W bound the ratios for each adjacent pair of
position words \((P_i,P_{i+1})\). At even width it suffices to
bound just the **individual positions of even ranks**. Fix an
integer \(R\ge0\). On short peaks defined below, make a list of
bits per key and let D bound the ratios of the individual lists.
The [counter](rank_peak_bits.py) computes the period, midpoint
bit and physical pulse count in deterministic bit work
\[
                     \operatorname{poly}(n,1+R,W,D).
\]
There is also a bound \(\operatorname{poly}(n,1+R,W,M)\) where
M counts occurrences of the least frequent of **three** outcomes
per key, summing over the keys. A key with just two outcomes costs
zero in M. The number of keys is charged in both bounds.

    from rank_peak_bits import PeakBits
    table = PeakBits()
    print(table.packed(16, radius=8))
    print(table.work)

This leaves growth of W and the additional bit histories open.
Subexponential bounds on W and either D or M at some
\(R=\exp(o(n))\) would suffice. If the radius is unknown, try
all radii by dovetailing, giving radius R a share proportional
to \(1/(1+R)^2\).

## The three outcomes

Take \(X=P_i,\ Y=P_{i+1},\ Z=P_{i+2}\). Use \(2\le i\le n-2\),
omitting odd i at even widths. A peak is a constant interval
\([s,e)\) of Y entered by a move right and left by a move left.
Use only completed peaks with \(e<p\) and \(2\le e-s\le n\).
The stays end at \(s+1,\ldots,e-1\). The key consists of i,
the site \(Y(s)\), the number of stays and the last R positions
of Y strictly before s, truncated at time zero.

For every stay ending at t the [rank gate](rank-history.md#result)
permits two cases.

* J means \(X(t)=Y(t-1)\) and \(Z(t-1)=Y(t-1)\).
* F means \(X(t)\le Y(t-1)-2\), with no condition on Z.

Consecutive stays are all of one type by unit speed. Every F run
is the interior of a peak, by the
[excursion rule](rank-fringes.md#what-one-rank-can-hide).
A run of r J stays forces at least \(r-1\) successive J stays of
the next rank. Indeed that rank must remain tied on all r inputs,
and its updated left neighbor is at the same site. The last
rank cannot use J, so \(r<n\). The second rank cannot use F by
its position bound. At even widths the same holds for
[every even rank](native-arch.md#1-one-walk-for-each-pair-of-particles).
This explains the choice of cuts.

Write A for the indicator of J on the peak, readable on \((X,Y)\).
Write B for the indicator of a split
\(Z(t-1)>Y(t-1)\) on **at least one** of its stays, readable on
\((Y,Z)\). The possible outcomes are

| Outcome | A | B | Extra bit C |
|---|---:|---:|---:|
| J | 1 | 0 | 0 |
| F with a split | 0 | 1 | 0 |
| F without a split | 0 | 0 | 1 |

Append C to the list for this key, in order of completion.
The identity \(A+B+C=1\) enforces disjointness of A and B on
the entire list. Each of the two neighboring pairs recognizes
the key independently. The counter never needs their joint
history over all ticks.

## Recovering the next particle from a tie test

There is another description of W at either parity. For each rank
except the last use its U and D movements and two stay symbols
distinguished by whether it is tied to the **right** on the input.
This distinction can leave J and F indistinguishable. A bound on
the individual ratios of these four-letter words suffices for W
up to a polynomial in n. Conversely each such word follows from
adjacent positions with a one-tick margin.

In fact the first non-U step starting at or after a time t
determines whether the particle is tied to the right at t. On D
it cannot be tied. On a stay the symbol says. Each preceding
U preserves the tie status, since a tied follower also moves left
and a separated follower stays put. A run of U has length less
than n. One may use the periodic continuation for this lookahead.

Thus given initial X and Y and this word for X with n extra
symbols, walk both particles. When the old Y is one beyond the
new X it moves left, and at a larger gap it stays. When they
coincide, use the **output** tie test for X to choose between
a stay and a right move of Y. This reads the pair using just the
word for X. A length-k pair factor therefore costs at most
\(n^2\) choices of initial positions times the factor count at
length \(k+n\), allowing at most \(k+n\) extra factors for
wrapping.

At even width each even X has only J stays, all tied to the
right, so the positions of X itself give this word. For the
pair immediately to its left use
\(P_{i-1}(t)=\min(P_i(t-1),P_i(t))\) at even i, with zero at
the start. Hence individual even positions suffice for all the
adjacent position ratios. The extra bits above take care of
the choice that remains when checking separately copied words.

## Verifying a proposed interval

Use one base word per adjacent pair. A letter records the two
positions before and after the tick, with the following information
at both ends for each particle.

* Keep the number of stays in its current constant run, capped
  at \(\max(n,R)\), whether a right move began it, and its
  R preceding positions, truncated at the start of the lap.
* In the pair where this particle is on the right, mark whether
  a J has occurred in this run. In the pair where it is on the
  left, mark whether a split occurred on any stay.

These fields update within the pair. Upon a movement append the
old constant run to the stored past and take the last R symbols.
The capped length is sufficient. The two marks are kept in
separate words.

Every offered letter is a copy from that same clock's verified
past. Check the first tick literally, continuity of each base
word at consecutive letters, and equality of the shared position
and run data, excluding the marks. All of these tests are
[grammar projections](level-history.md#finding-the-records).
For each key actually closing inside the trial, project the A
and B lists from the two words and take the corresponding number
of offered C bits. Reject shortages and use the
[three-term sum check](carry-return-linear.md) on \(A,B-1,C\).
For the open run at the end of the trial reject two simultaneous
marks. The beginning of a run before the trial is covered by
continuity with the first literal tick.

To prove sufficiency, each copied letter satisfies the rank gate's
conditions internal to its own pair. The pair on the left of Y
checks the gap to the updated X, including whether a stay would
be J or F. The pair on the right verifies that a move right has
room. The only possible error left is a J stay at a split. This
would set both marks. The open-run check catches it unless the
run closes. At a closure the letter with the J mark forces the
run to have fewer than n stays. The letter with a split mark
forces it to be a peak, since the original stay had to be F.
Both facts are properties of the genuine closing letters with
their stored summaries, even across a copy seam. Thus this key
was checked and two marks contradict the sum. Omitted cuts have
no F and their right pairs can never split during a stay. The
first and last rank rules are internal to their only pairs.
This proves exactness by induction on ticks and rank. Conversely
true records pass every test.

## Discovery and costs

Apply [unequal clock discovery](level-history.md#finding-the-records)
to the base and bit words. The implementation uses binary search
for the longest accepted prefix and consumes precisely the
projected counts. A successful copy cannot return to the root.
The final position would be zero, absent on all earlier outputs
of the last pair. The next literal root hit gives p. For even p
read the final position after \(p/2\) steps for the midpoint test.
Width one is direct.

The ratios of the base records are polynomial in \(n,1+R,W\).
For a length-k factor, choose a length-\((k+1)\) pair factor
and the two initial summaries. The numerical fields have
polynomially many choices. Each past field is a single position
factor of length R or one of at most R shorter initial prefixes.
After these choices the records are forced. The same count for
the past fields bounds the number of distinct keys by a
polynomial. This avoids enumerating all possible length-R words.
The [phrase bound](local-history.md#4-bounding-the-number-of-phrases)
on each clock gives the first work estimate, including discovery,
since the period has \(O(n)\) bits.

For the M estimate give each base word a polynomial-size grammar
by the same factor bound. Projection then gives separate small
A and B words for every key. If C is the least frequent outcome,
start with the constant zero word. If A is least frequent start
with \(1-B\), and if B is least frequent start with \(1-A\).
Obtain C by editing just the positions of the least frequent
outcome. Each length-k factor affected by a single edit has at
most k choices of start. This proves the claimed ratio bound
without telling the counter which prediction or edits to use.

## Finite checks

The [census](rank_peak_census.py) reads literal packed laps.
Mixed keys contain all three outcomes. Moving from no past to
R equal to n reduces M on these examples and increases the
number of keys. Neither trend establishes a growth bound.

| n | Keys at 0 | M at 0 | Keys at n | Mixed at n | M at n | M at 4n |
|---:|---:|---:|---:|---:|---:|---:|
| 16 | 24 | 8 | 172 | 0 | 0 | 0 |
| 26 | 41 | 80 | 370 | 0 | 0 | 0 |
| 31 | 636 | 13,778 | 42,475 | 2 | 22 | 20 |
| 34 | 95 | 220 | 957 | 0 | 0 | 0 |
| 35 | 1,292 | 26,898 | 99,900 | 3 | 8 | 0 |
| 36 | 273 | 1,766 | 4,690 | 2 | 3 | 0 |
| 42 | 1,056 | 22,865 | 86,039 | 10 | 50 | 16 |
| 50 | 1,828 | 57,333 | 192,086 | 24 | 169 | 88 |

    python3 rank_peak_census.py 16 26 31 34 35 36 42 50
    python3 -m unittest test_rank_peak_bits

The [tests](test_rank_peak_bits.py) compare strip records with
literal paths, check incomplete runs and incorrect bit offers,
and compare counts and discovered words through width 18.
