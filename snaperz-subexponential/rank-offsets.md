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
