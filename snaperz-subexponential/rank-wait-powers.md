# Only conflicts inside long repetitions can obstruct prediction

The [local test](rank-wait-context.md) can ignore every
conflict outside a high power of a shared pattern. Inside
a power the evidence on the right can use an entire
period's worth of gap letters, even when the period itself
is huge.

## A weaker sufficient test

Use the H blocks, s bits and C list of pairs \((Z,m)\)
of the [block criterion](rank-wait-context.md#two-lists-seen-from-different-edges).
Write \(b_i\ge1\) for the guaranteed number of pairs in
block i. Its actual contribution to C has length
\(b_i+s_i\). Take an integer \(J\ge1\).

Pick two blocks at the same site, and a positive integer p.
Require all of the following for a conflict.

1. Their H neighborhoods of radius \(Jp\) agree and
   read a p-periodic word with least period p. Require
   these neighborhoods to fit without wrapping in the
   chosen linear block list.
2. Write B for the sum of b on one full period of this
   pattern. Starting at the first C position of each
   block, the first b pairs agree **with B more pairs
   on each side**. Here b is the common guaranteed count
   for the central block. Use cyclic C neighborhoods.
3. The two central s bits differ.

**Theorem.** If there is no such conflict,
\(F\le\operatorname{poly}(n,M,J)\) at every width.
One may again include the block index modulo f in H
at polynomial cost in f. With \(J=1\) the test compares
a subset of the pairs considered at radius one in the
local test and uses at least as much context on those
pairs.

Consequently, if the single-mask score M stays
subexponential but the prediction score F grows
exponentially along a subsequence, for some constant
\(c>0\) these conflicts must occur with
\(J\ge 2^{cn}\) there. This demands exponentially many
repetitions **on both stretches**. No exclusion for
general packed laps is proved here.

## Packing words with some context

We need a variant of the [bin bound](rank-prefix-code.md#reading-an-unmarked-text-with-one-code).
Let a text have a g-rule grammar. Take a collection of
parses of substrings into tokens. The dictionary contains
r different tokens. A token has a fixed spelling of
length from B through \(2B\). Its identity may carry
information beyond this spelling. The parses can overlap.

Consider m successive tokens of each parse, preceded
by one and followed by at least five further tokens.
At the start x of each of the m tokens, suppose that
the text on
\[
                        [x-B,x+4B)
\]
determines the token's identity throughout the collection.
This compares actual occurrences, without requiring a
decoder on arbitrary inputs. Then the m-words of token
identities number at most
\[
                  O\big(g (r+1)^{10} m\big).              \tag{1}
\]

Descend to the lowest rule containing the spelling of
all \(m+6\) tokens, with exactly one before and five
after. Measure starts of the m-word from the join in
bins of \(\lceil B/4\rceil\) positions. Each rule has
\(O(m)\) relevant bins. Within a bin the common rule
text supplies all the required context.

Fix the preceding token and first token, at cost at
most \(r^2\). At any one start the target identities
are now determined, by reading their neighborhoods in
order. If there are multiple distinct starts, the common
two-token spelling overlaps itself at distances less
than \(B/4\). As in the original bin bound, its least
period q is less than \(B/4\), and all starts have the
same phase modulo q. Repeat from the earliest preceding
token start and let t be the first letter of disagreement
with the rule, or its end. The preceding and first
tokens of every occurrence lie wholly before t.

If all m token decisions of a candidate use only letters
before t, the periodic text determines the entire target.
All such candidates agree by induction through the
decisions. Otherwise a decision at some x has
\(x+4B>t\), so t is inside the extended spelling.
For this candidate take the last token start y at
or before \(t-4B-q\), starting the search at the first
target token. If there is none, take that first token
start itself. Name the consecutive tokens from y through
the one containing t.

This takes at most eight names. Indeed \(t-y<6B+q\)
by the maximum token length, and each token has length
at least B. Even in the fallback case the string starts
at least q positions before t because the first token
was entirely periodic. Its first q letters fix the phase
and the first disagreement fixes y relative to t. The
named list thereby fixes y in the rule.

For two candidates giving the same list, all decisions
strictly before y in their target prefixes use only
periodic letters. In the fallback case this prefix is
empty. Otherwise \(y\le t-4B-q\) guarantees the claim.
The two prefixes agree through the shorter one, because
the starting phases agree and each step uses the same
periodic neighborhood. Unequal prefix lengths would
separate the two starts by at least B, since y is the
same for both. Thus the starts coincide. Counting names,
bins and rules proves (1).

## Use whole periods as tokens

It suffices to bound the factor ratio on the block list
for the joint word of H and the name of the block's
complete C substring. The [record sum proof](rank-wait-context.md#from-block-names-to-the-positive-waits)
then applies unchanged.

Let g bound the grammar sizes for C and the two separate
M readings on blocks. Use the complete forward and
reflected data in each block. H is common to the readings,
and the pair of readings determines the C substring
of the block, by integration starting at the first
ordinary episode. If there is only one episode type,
use the direct cases in the record sum proof.

At factor length k use the [two template groups](rank-prefix-code.md#fixing-the-shared-period)
with a margin of \(100(J+1)k\) on each side and bins
of \(\lfloor k/8\rfloor\) starts for \(k\ge16\).
Shorter factors cost \(O(g^2 k)\) by multiplying the two
factor counts. Boundary loss is \(O((J+1)k)\), and there
are \(O(g^2(J+1)^2)\) groups. If the relative offset
is fixed, one position in the first bin determines the
target, for at most k possibilities.

Otherwise the shared H in the coordinates of the first
bin repeats with least period \(p<k/4\) on
\([-50(J+1)k,50(J+1)k)\). This follows by comparing
the different offsets into the second template. Begin
tokens at multiples of p in these coordinates. Each
token consists of p blocks and its identity is the
ordered list of their separate C substrings. The spelling
is their concatenation. Its length is between B and
\(2B\) for the same B throughout this group.

Take \(m=\lceil k/p\rceil+1\) tokens beginning at the
token covering the target start, with one additional
token before and five after. These and an extra following
period fit in the repeating H interval, even with \(Jp\)
margins. The H word of one token is primitive. By the
[double-period argument](rank-prefix-code.md#whole-periods-as-code-symbols),
each of the two M readings supplies at most \(2g\)
different p-block words on these starts. Thus at most
\(4g^2\) token identities occur, including the extra
tokens.

For the m target tokens, a neighborhood \([x-B,x+4B)\)
determines the identity of the token beginning at x.
To see this compare two actual starts with the same
neighborhood. Read the p blocks from the beginning.
At each step the H phase is the same. Their H margins
agree through \(Jp\) blocks on both sides, with least
period p since they contain two full primitive periods.
The first b pairs of the next block and their B-letter
extensions fit in the two matching neighborhoods.
Indeed, fewer than \(2B\) pairs precede the current
block inside a token and \(b\le B\). The no-conflict
condition forces the same s, thus the same substring
length and contents. Continuing proves identical token
identities.

Now (1) gives at most \(\operatorname{poly}(g)m\)
different m-words for the group. Multiplying by the p
offsets of the target inside its token costs only
\(\operatorname{poly}(g)k\). Summing over the groups
proves the theorem.
