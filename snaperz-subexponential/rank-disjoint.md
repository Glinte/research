# Paying only for new substrings that resist an arithmetic check

Take two binary words X and Y given by separate concatenation
grammars of equal output length N. We want to verify that there
is no simultaneous one. A full grammar of the joint word can be
much larger than those of the inputs. Some of its substrings
may be easy to check by other means, even if they are all
different. We can omit **all** those substrings from the factor
ratio used to bound the verification time.

## A check on one interval

Fix an integer \(L\ge1\). Call an interval easy if some modulus
\(1\le q\le L\) works as follows. In each residue class list
the positions of the ones in each input. Require at least one
of the following, separately for each residue.

* One list has at most L positions.
* In **each** list the consecutive differences have at most
  L constant runs.

A list with fewer than two entries has no differences. Every
subinterval of an easy interval is easy, even if the positions
are renumbered, by rotating the residues. The test allows one
list to be completely arbitrary in the first case.

To check this, try each q and store for each rule and entering
phase the [lists by residue](rank_progressions.py), keeping the
first and last position and the run lengths of consecutive gaps.
At joins shift the right lists and add the gap at the seam.
A list exceeding the run budget stays over budget on every
extension and already has more than L entries. For a short list
probe those positions of the other grammar. Otherwise the first
point and the constant runs give at most \(L+1\) arithmetic
progressions per list. Check all intersections by congruences
and clipping. This is polynomial in L, the grammar sizes and
\(\log(2+N)\). Success or a detected conflict decides the
interval outright. If no q works, call the interval difficult.

## A bound for the whole word

For k a power of two let \(f_L(k)\) count **different joint
k-words** on difficult intervals. Include all starts, without
wrapping. Assume
\[
                        f_L(k)\le Lk
\]
at every such length. The [scanner](rank_disjoint.py) decides
disjointness in deterministic polynomial bit work in the sizes
above. Even without the assumption it respects that time bound.
It can then report an exhausted budget, and never gives an
incorrect decision. The assumption passes to every prefix and
to larger L.

Test the entire interval first. On an inconclusive result visit
a binary subdivision from left to right, padding out to a power
of two but splitting every node that straddles the end. Stop
at easy intervals. On a difficult block of length k starting
at t, look for an earlier start of that joint word, **allowing
overlap**. A match proves that the block is correct. Indeed the
first copy starts in the verified prefix and each position can
be translated backwards by the difference in starts until it
lies in that prefix.

It suffices to search across the ends of the completed leaves,
including t. The earliest previous copy cannot be inside an
easy leaf by heredity. If inside a leaf accepted by copying it
could be moved farther back. Thus its start is in
\([e-k+1,e-1]\) for some such end e. Clip at zero. Each
[short compressed search](local_history_words.py) on this
range returns no match or one arithmetic progression. Intersect
the two progressions to decide whether there is a joint match.
The search never needs a grammar of the joint word.

Split only on failing to find a copy. Suppose this happens h
times at length k with \(h\ge2\). Omit the first split. For
each intermediate split take the k starts from \(t-k\) through
\(t-1\). Each admits a length-\(2k\) word since the preceding
and following splits are each at least k ticks away. For the
last split use just \(t-k\), which always fits. Each extended
word contains the difficult block at a specified offset, so is
difficult too and has no earlier occurrence. The ranges of starts
are disjoint. Thus \((h-2)k+1\le 2Lk\), giving at most \(1+2L\)
such splits per level. Enforce that budget even on false
proposals. There is also at most one split straddling the end
per level. This bounds all visits and searches, including all
grammar slices of logarithmic height.

The proof works with any hereditary class of intervals with
a direct compressed test. It also works with more input words
by intersecting a progression from each. The proof uses
heredity of eligibility, independently of whether a direct
test on an eligible interval accepts or reports a conflict.

## Why the two methods can both matter

Let \(m=2^j+1\). On a long first half place ones in X at
multiples of \(2m\), in Y at positions congruent to one modulo
\(2(m+1)\). This half is easy at scale one. When the half has
length at least \(2m(m+1)+2(m+1)\), its length-\(2(m+1)\)
words at even starts give at least \(m(m+1)\) choices by
reading the two phases. Thus the usual joint ratio is at
least \(m/2\).

Append the complementary words obtained by iterating
\(0\mapsto01,\ 1\mapsto10\) from opposite letters. Each
length-k factor in this half lies in two aligned substitution
blocks of the next power-of-two length at least k. The four
choices of letters and that length give fewer than \(8k\)
joint words. At most k additional words cross the join. Thus
scale nine suffices for the theorem regardless of the period
sizes and the number of iterations.

The [tests](test_rank_disjoint.py) check all pairs through six
bits, direct counts on short random words, a pair with
\(j=64\) and a mixed example of length \(2^{53}\). The mixed
example fails the whole-interval arithmetic test at scale four.
It passes by combining arithmetic and copying at that same
scale. A change at the end is detected.

    python3 -m unittest test_rank_disjoint

## Arbitrary local constraints on a fixed number of words

The [finite alphabet scanner](rank_relation.py) checks whether
the tuple of current letters belongs to a given relation at
every position. Take a fixed number r of input grammars and
assume the relation is decidable in polynomial time on one
tuple. Use the same complexity theorem with this definition of
easy. Accept lengths through 64 for a literal check. Otherwise
choose **one** modulus \(q\le L\) for the interval. Within
each residue and each word, allow one default letter. For each
other letter require that its occurrences in this residue
have at most L constant runs of consecutive differences.

This is hereditary. Represent the default by the whole
residue minus the sum of the other indicators. All indicators
are now short signed sums of finite progression indicators,
using the [gap summaries](rank-product-progressions.md#exact-arithmetic-for-an-interval).
For every forbidden tuple expand the product of its indicators.
Intersect the r progressions of each term and sum the signed
sizes. The total is precisely the number of forbidden positions,
so cancellation cannot hide an error. Enumeration costs
polynomial work because r is fixed and only grammar terminals
need be considered. [Tests](test_rank_relation.py) exercise
cancellation, random four-input relations and the copy test.

    python3 -m unittest test_rank_relation
