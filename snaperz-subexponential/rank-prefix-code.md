# Synchronizing two compressed words by a variable-length prefix code

Suppose three words have binary concatenation grammars
with at most g rules each, counting terminals. The words are
\[
           (H,X),\qquad (H,Y),\qquad
           C=\prod_{i=1}^N c_{H_i}(X_i,Y_i)
\]
where the product denotes concatenation. For each fixed
letter h of H the code \(c_h\) is injective and prefix-free
on the pairs used with h. Its codewords have positive
lengths between \(b_h\) and \(L b_h\), with \(L\ge1\).
There is **no bound on the ratio between different h**.
Take \(b_h\) to be the shortest used length at h.
C has no boundary marks. The codes need not be supplied
as part of any algorithm.

**Theorem.** The joint word \((H,X,Y)\) has at most
\(O(L g^9 k)\) different length-k factors for every k.
In particular it has a grammar of size polynomial in
\(L,g,\log(N+2)\) by the
[factor bound](local-history.md#4-bounding-the-number-of-phrases).

The side information H can change the code at every letter.
The only place we need to decode from C is where H repeats.
A whole period of H can then be treated as one letter,
even if it is exponentially long. The main point is to pay
for neither its length nor the minimum codeword length.

## Reading an unmarked text with one code

Fix an injective prefix code on r symbols, all codewords
having lengths in \([b,Lb]\) with b a positive integer.
Take **all** substrings of a text with a g-rule grammar
that are concatenations of exactly m codewords. Even
allowing different parsings at overlapping positions,
the number of different decoded m-words is
\[
                          O(L g r^3 m).                    \tag{1}
\]

First bound the number of decoded words with starts in
any one bin of \(\lceil b/4\rceil\) consecutive text positions.
Group by first symbol. We claim at most \(1+r+r^2\)
decoded words per group. With only one start this follows
from the prefix condition. Otherwise all starts bear the
same first codeword U and lie less than \(b/4\) apart.
Two overlapping copies make their distance a period of U.

Let p be the least period of U. Every start differs from
the earliest by a multiple of p. Indeed p and any such
distance d are less than \(b/4\), so the length-p prefix
occurs again at offset d inside U. The first p letters
form a primitive word by minimality of p. Its distinct
rotations force \(p\mid d\).

Repeat those p letters forever from the earliest start.
Let t be the first position of disagreement with the text,
or the end of the text if no disagreement occurs. All
first codewords finish before t, since they agree with the
repetition and overlap. Any m-word that avoids t decodes
the same periodic input from the same phase, so contributes
at most one answer.

For a word containing t, consider the codeword containing
it. If that codeword starts at least p positions before t,
name it. Otherwise name it together with its predecessor,
in order. The predecessor exists since the first codeword
avoids t. In both cases the named string starts at least
p positions before t. Its first p letters determine the
phase, and its **first disagreement** with that phase of
the repetition determines the offset of t. Thus the name
fixes its starting position in the text.

For any two starts giving this name, the portions before
the named string parse identical periodic inputs. Their
decoded prefixes agree through the shorter one by the
prefix condition. Unequal prefix lengths in symbols
would differ by at least b in text length, impossible in
one bin with the end of the prefix fixed. Hence the
starts coincide. This proves the bin claim.

For every occurrence of an encoded m-word of length at
least two, descend to the lowest rule containing it. Its
start in that rule lies within \(mLb\) letters before
the rule's join. There are \(O(mL)\) bins per rule.
A rule always spells the same text, so the bin claim
counts all occurrences using it. Encoded length one
costs at most r additional words. This proves (1).

## Fixing the shared period

We prove the theorem. For \(k<16\) use the product of the
two individual factor counts \(gk\). For larger k ignore
at most \(16k\) starts without \(8k\) letters of margin
on both sides. In each of the first two grammars take
the lowest rule containing the k-factor with those margins.
Record the rule and the bin of the factor's starting
position within it, using bins of width
\(\lfloor k/8\rfloor\). There are constantly many bins
per rule since the enlarged factor crosses its join.
This gives \(O(g^2)\) groups of starts.

Within a group measure the two positions from their
respective bin beginnings. Write them as x and y. If
\(y-x\) is fixed then x specifies both factors, giving
at most k joint factors. Otherwise, in the first rule's
coordinates the H word on
\[
                             [-5k,6k)
\]
has a period smaller than \(k/4\). Indeed for every
occurring offset \(d=y-x\) it agrees there with the
second rule's H shifted by d, thanks to the margins.
At two positions separated by a difference of offsets
one can use the same letter of the second rule.

Let p be the least period on this interval. Use blocks
of p consecutive positions starting at multiples of p
in the first rule's coordinates. Their H word is the
same primitive word B. Every target is contained in
\[
                     m=\lceil k/p\rceil+1
\]
blocks starting at the last block boundary at or before x.
Every one of these blocks and its following block fit
in the interval and in the two readings of this occurrence.

## Whole periods as code symbols

Across these blocks there are at most \(2g\) possibilities
for the entire p-letter X word of a block. To see this,
read the block and its successor in the first grammar.
The H projection is BB. At a fixed lowest rule containing
this pair, any two such starts less than p apart would
give equal length-p factors of BB at distinct rotations.
This contradicts primitivity. There are fewer than \(2p\)
possible positions of the join, hence at most two such
starts per rule. The same argument applies to Y in the
second grammar, because both readings have BB there.

Thus there are at most \(4g^2\) joint block symbols. Give
each the code obtained by concatenating its p constituent
codes. This is prefix-free since every block uses the
same list B of p codes. Starting at a block boundary,
the first differing constituent already prevents either
encoding from being a prefix of the other. The lengths
are between b and Lb for the **same**
\(b=\sum_{i=1}^p b_{B_i}\).

Apply (1) to the third grammar. The m-block words in this
group have at most \(O(Lg^7m)\) possibilities. There are
only p offsets of the desired k-factor inside the first
block, and \(mp\le k+2p\). This gives \(O(Lg^7k)\) joint
factors in the group. Summing over the groups proves the
theorem.

## Decoding just a function of the two inputs

The same bound holds for \((H,T)\) if \(T_i=f(H_i,X_i,Y_i)\)
and the code at h is injective and prefix-free on the
**values of T** used with h. It need not distinguish
input pairs giving the same output value.

Indeed with a fixed relative offset the two factors still
determine the target. In the periodic case map each joint
block symbol to its T block. This can only decrease the
alphabet size, and concatenation with the fixed B again
gives a prefix code on that alphabet. Apply (1) exactly
as before. In particular one may take T itself to be the
list of output letters in a record when these lists form
a prefix-free set for each h.
