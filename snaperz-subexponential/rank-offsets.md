# When do two simple edge histories become complicated together?

The [two-mask theorem](rank-local-pairs.md) asks for a bound
on pairs of neighboring collision records. One obstruction to
using single edges is now exact. **The same two patterns must
line up at many nearby offsets.** We can ignore occurrences
with a nearby copy of their own pattern. In particular we need
no information about the alignment of two long constant runs.

## A test on separate words

Take equal-length finite words X and Y. Write \(E_X,E_Y,D\)
for the factor ratios of X, Y and their joint word, respectively.
These count distinct length-k substrings divided by k, without
wrapping, maximized over k and taking at least one.

For each power of two m mark a start x in X if the length-m
word starting there has **no other occurrence** at distance
at most \(m/8\) in X. Mark starts y in Y independently.
Fix one m-word U in X and one m-word V in Y. Count the
**distinct integers**
\[
   y-x,\qquad |y-x|\le m/32,
\]
over marked occurrences of U and V. Let H be the maximum of
one and these counts over all choices of m, U and V. Multiple
occurrences with exactly the same offset count once.

**Theorem.** With absolute constants and arbitrary alphabets,
\[
                 H=O(D),\qquad D=O(E_X E_Y H).
\]
The same result holds if we restrict to U and V whose least
periods are both greater than \(m/8\). Every occurrence of
such a word is automatically marked by the overlap test.

Apply this to \(X=M_j,\ Y=M_{j+1}\) on the inverse packed lap,
including its initial root. Write E for the largest individual
edge ratio and take the largest H over adjacent edges. The
existing counter finds the period, midpoint bit and pulse count
in deterministic \(\operatorname{poly}(n,E,H)\) bit work from n
alone. A subexponential bound on the pair ratio is equivalent
to subexponential bounds on **both** E and H. Their growth is
open. Neither the edge words nor a list of offsets is supplied
to the counter.

## Each offset gives many distinct joint factors

Choose one witness pair of starts per offset. For fixed x there
is at most one possible y, since two such y would be at distance
at most \(m/16\). The chosen x are thus distinct and spaced
more than \(m/8\) apart. Discard witnesses within \(2m\) of
the ends of the words, losing only a constant number.

Put \(w=\lfloor m/32\rfloor\). For each remaining witness take
length-\(2m\) joint factors starting at \(x-i\), for all
\(w\le i\le 2w\). Each contains U at i and V at \(i+y-x\).
If two such factors agree, their i must agree. Otherwise one
would contain a second U within w of a marked occurrence.
The V positions must then agree by the same reasoning, so the
offsets agree. We have at least \(m/32\) different factors per
remaining offset and at most \(2mD\) in total. This proves
the first bound.

## A linear number of templates at one scale

Fix a dyadic target length k. In X cover all length-\(66k\)
words by intervals of length at most \(67k\) as follows.
Take the earliest start whose word has not yet been covered.
Save that start and cover its word and the next \(k-1\)
starts, stopping at the end if necessary. Repeat, skipping
every word already covered wherever it next occurs.

There are at most \(67E_X+1\) saved starts. Each is the first
occurrence of its word. Except possibly the first, each gives k
distinct length-\(67k\) words starting from k ticks before
the saved start through one tick before it. Each such extended
word is new at its start because it contains the new word at
a specified offset. No start is used twice since saved starts
differ by at least k. The same count holds in Y.

Discard the \(O(k)\) joint target starts lacking \(33k\)
positions on either side of the start. For every other start,
find its centered \(66k\) window in one of the saved intervals
of each word. Group the targets by this pair of intervals.
There are \(O(E_X E_Y)\) groups. Within a group put the origin
of each template \(33k\) ticks after its saved start. A target
starts at some \(u,v\in[0,k)\) in those coordinates.

In particular the two **fixed** template words on
\([-32k,32k)\) really occur in the input words near the target.
Indeed this interval fits inside both matching windows since
each window has radius \(33k\). The second center minus the
first in the actual histories is
\[
                            d=u-v .
\]

## Counting the phases in one group

If both fixed words have least period greater than \(8k\),
there are at most H choices of d by the test at \(m=64k\).
For each d there are at most k choices of u and then v is
known. This gives at most kH factors.

Otherwise one word has least period \(p\le 8k\). Choose it
as the first, swapping sides if necessary. Inspect the other
word on \([-16k,16k)\). If that interval has a smaller least
period, swap and use that smaller value for p. Thus, for \(r=16k\)
without this last swap or \(r=8k\) with it,

* the first word has least period p on \([-2r,2r)\),
* the second word has least period at least p on \([-r,r)\).

Indeed an interval containing two full periods of a word of
least period p keeps that least period. Its p-letter repeating
block is primitive, so two length-p factors at distance
strictly between zero and p cannot be equal. This applies to
the original first word after a swap since \(2r\ge 2p\).

Take the smallest dyadic m with \(m\ge 2p\). We have
\(m<4p\) and \(m\le16k\). Somewhere inside the second
interval of length \(2r\) there is an m-word V with least
period greater than \(m/8\). Otherwise adjacent m-words
would have the same least period, since their overlap
contains at least two copies of each period. They would
then give a single period at most \(m/8<p\) throughout.
Let c be the start of V in second-template coordinates.

For any occurring shift d the same physical position has
first-template coordinate \(c+d\). Split residues of \(c+d\)
modulo p into consecutive bins of \(w+1\) integers, where
\(w=\lfloor m/32\rfloor\). There are at most 16 bins since
\(p\le m/2\). Within a bin, subtract the distance i to its
left endpoint. The length-m word U at \(c+d-i\) in the first
template is fixed by that residue, has least period p, and
fits inside the periodic interval since \(|d|+i<r\).
Thus the pair U,V is witnessed at offset i. The test allows
at most H different i per bin. This bounds the number of d
residues modulo p by \(16H\). Fixing v and the residue of d
determines both target factors, giving at most \(16kH\) per
group in this case too.

This proves the upper bound at dyadic k. Extend shorter factors
to the next power of two, charging at most that many starts for
the right boundary. This changes only the absolute constant.

## Requiring agreement around the patterns

There is a stronger test. At a marked length-m word require
that the \(m/2\) symbols **on each side** are present. Count
offsets only for copies agreeing throughout those larger words.
Keep the isolation test on the central m symbols alone. Call the
maximum \(H_*\), dropping \(m=1\) and again taking at least one.
Then
\[
             H_*\le H,\qquad D=O(E_X E_Y H_*).
\]
In particular a pattern consisting of many zeros and a final one
now has to recur with the same continuation.

For the proof use windows of \(130k\) in the cover argument,
with at most \(131E_X+1\) saved starts in X, and analogously
in Y. There is agreement on the fixed template intervals
\([-64k,64k)\), so the first case at \(m=64k\) has all the
required margins.

In the periodic case use the same two nested intervals as
before, with one refinement. If the second inspection causes
a swap but the smaller period is **greater** than \(4k\), both
words on \([-16k,16k)\) have least period greater than
\(4k\). The original first word retains its period there by
the rotation argument. Use the test directly at \(m=32k\)
with its margins. This again leaves at most \(H_*\) shifts.

In every remaining case we have \(m\le r\). This is immediate
for \(r=16k\), and follows from \(p\le4k\) for \(r=8k\).
The selected V has its margins in the second template. In
the first template
\[
                        |d|+i+m/2 < r
\]
since \(|d|<k\le r/8\) and \(i\le m/32\). Thus the margins
around U also lie inside the periodic region. They are fixed
throughout each residue bin, so the phase count still works
with \(H_*\). The small scales \(m<32\) have only offset zero.

## Measuring the offsets

The [scanner](rank-offsets.cpp) names dyadic words by exact
pairs of half-word names. Marked starts are computed by looking
for equal names within the exclusion distance on either side.
With margins, group the surviving starts by their full length-2m
word. The scanner can skip a pair of groups if **each** group
has the following property. Shifting every start left by one
lands in one common marked group of the same word sequence.
The two new groups realize all the old offsets. The minimum
start strictly decreases, so some maximizing pair is inspected.

The columns x and y identify representatives of the two words
by the starts of their outer windows. Those representatives
can be far apart. The final columns give the actual offsets
over all qualifying copies. A maximum of one needs no witness.
The scan uses explicit laps, only for measuring this criterion.

    g++ -O3 -std=c++17 -Wall -Wextra -pedantic rank-offsets.cpp -o /tmp/offsets
    /tmp/offsets --check $(seq 2 21)
    /tmp/offsets --plain --check $(seq 2 21)
    /tmp/offsets $(seq 22 42)
    /tmp/offsets --plain $(seq 22 42)

The check compares the running maximum against literal
enumeration after each site. It also compares both versions
on pairs of periodic pulse trains, including unequal periods.

| Width | Period | H | \(H_*\) |
|---:|---:|---:|---:|
| 19 | 936 | 2 | 1 |
| 26 | 4692 | 3 | 1 |
| 31 | 115318 | 6 | 1 |
| 35 | 201661 | 7 | 2 |
| 36 | 37586 | 3 | 1 |
| 37 | 386156 | 9 | 2 |
| 39 | 705972 | 11 | 2 |
| 41 | 382552 | 9 | 2 |
| 42 | 185444 | 6 | 1 |

Through width 42 the only widths with \(H_*>1\) are 35,
37, 39 and 41. At width 31 the maximizing unpadded words at
site 28 both consist of 511 zeros and a final one. The six
offsets are \(-1,0,2,6,9,15\). Requiring both margins removes
this example. At width 35, site 32, a surviving example has
m equal to 32. The 64-tick left pattern has a single hit at
index 33. The right pattern has hits at every odd index from
37 through 63. Its two starts at 37687 and 38640 align with
left starts at 37688 and 38640. This witnesses offsets
\(-1,0\). The observed small maximum gives no general bound.
