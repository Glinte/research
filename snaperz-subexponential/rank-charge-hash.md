# One stationary binary reading of short windows

Let X be any periodic word, with a period P, over an arbitrary
finite alphabet. Let \(N_X(k)\) count its distinct cyclic k-words
and \(E(X)=\max_{k\ge1} N_X(k)/k\). Fix a positive integer H.
Choose a function h giving independent fair bits on any set
of at most \(2H\) distinct words of length \(9H\). Read
\[
                        Y(t)=h(X[t,t+9H)).
\]
The **same** h is used at every tick. There is no time field.

**Theorem.** Always \(E(Y)\le 9H E(X)\). With probability at least
\[
                1-\min\{P,12H E(X)\}^2\,2^{-H/2},              \tag{1}
\]
simultaneously for all \(k\ge1\),
\[
                  N_X(k)\le(k+9H)E(Y),\qquad
                  E(X)\le 10H E(Y).                           \tag{2}
\]
For example take \(H=8\lceil\log_2(2P)\rceil\). The failure
probability is then at most \(1/(16P^2)\). No factor depending
on the number of bits in a letter enters (2). The upper bound
follows since a k-word of Y uses just \(k+9H-1\) letters of X.

## The only collisions to allow

Compare two unequal letters at absolute positions a and b
modulo P. For each integer \(3H\le j\le6H\), compare the two
input windows starting at \(a-j,b-j\). They differ at offset
j. If one side has at least H distinct windows, retain H
comparisons with distinct windows on that side. With the
windows as vertices and the comparisons as edges, there are
between H and \(2H\) vertices. Every component has at least
two vertices. Equality of all compared bits thus costs at
least \(H/2\) independent fair bits, since every component
must be monochromatic.

A pair of length-\(12H\) words centered at a and b determines
all these comparisons. A union bound gives (1). From now on
assume the resulting event, so whenever all the compared bits
agree, **both** sides have fewer than H distinct windows.

On each side two of the first H windows are then identical.
Their displacement is a positive period less than H on the
central interval of length \(4H+1\), from \(a-2H\) through
\(a+2H\) inclusive, or the corresponding interval at b.
Indeed each compared window contains this interval. If
\(H=1\), a mismatch with equal compared bits is impossible.

## From local periods to one exit

Call a word short-periodic if it has a period at most H.
Two doubly infinite sequences with such periods agreeing on
\(2H\) consecutive letters agree everywhere. In fact if their
periods are p and q, the first admits comparisons at distance
q on at least p consecutive starts, hence everywhere. They
now agree on a full common period.

Suppose two length-k words of X differ but their Y readings
agree from offset \(-6H\) through \(k-1\). At every mismatch
both X words have the local periods just proved. Two successive
mismatches are at most \(2H\) positions apart, since agreement
on the \(2H\) letters immediately after a mismatch would force
the two periodic extensions there to agree even at that mismatch.
The first and last mismatches are likewise within \(2H\) of
the corresponding ends. Each side's intervals therefore cover
its word, and consecutive intervals overlap in at least \(2H\)
letters. Their periodic extensions agree on each side. Both
words are short-periodic, possibly with different periods.

If X has global period at most H then (2) is immediate.
Otherwise **each** k-word occurs at the start of a word of
length \(k+3H\) without a short period. Indeed take any such
extension. If it has period \(p\le H\), move the start forward
by p while its first \(k+2H\) letters keep matching the original
prefix. This must eventually fail, as unending success would
give X global period p. At the final matching start, the
length-\((k+3H)\) word has no short period. Such a period
would extend the same \(k+2H\) letters uniquely, forcing
another match at displacement p.

Choose one such extension per k-word. Their readings with
\(6H\) letters of left margin are pairwise distinct, proving (2).

## Loss in terms of alphabet size

Keep the very same window length with
\(H\ge8\lceil\log_2(2P)\rceil\). Write A for the size of the
alphabet of X, and choose a length k attaining \(E(X)\).
With \(K=N_X(k)\), we have with probability at least
\(1-1/(16K^2)\)
\[
               E(X)\le (145+72\log_2 A)\,E(Y).                 \tag{3}
\]
Indeed put \(b=8\lceil\log_2(2K)\rceil\le H\).
If X has period at most b, use \(K\le b\). Otherwise select
the K extensions above at scale b, of length \(k+3b\).
For each pair there is a mismatch with at least b distinct
windows on one side at offsets \(3b,\ldots,6b\) back from
that mismatch. If every mismatch failed this test, the
local periods argument would give both extensions a period
at most b. The windows still have length \(9H\), so they
contain all the required letters.

Fix just one such mismatch per pair before choosing h. The
failure probability is at most \(K^2 2^{-b/2}\), and otherwise
\(K\le(k+9b)E(Y)\). Now use \(K\le A^k\). The order of the
alphabet loss is necessary. A cycle of A different letters
has score A, while any binary reading on this cycle has
score \(O(A/\log_2 A)\) for \(A\ge2\) by the bound
\(N_Y(k)\le\min(2^k,A)\).

## Small descriptions of the binary rule

For a fixed encoding of the windows by w bits, one may take
all multilinear polynomials of degree at most
\(\lfloor\log_2(2H)\rfloor\) in these bits over the binary field,
with independent uniform coefficients including the constant.
Their values at any \(2H\) distinct inputs are independent.
Indeed any nonempty set annihilating the sums of all monomials
through degree d has at least \(2^{d+1}\) points. For degree zero
the size is even. For greater d split on a coordinate with both
values. Each side annihilates through degree \(d-1\), by multiplying
with that coordinate or its complement. This proves the claim
by induction and excludes any linear dependence of the evaluation
rows. For w polynomial in H this family uses
\(\exp(O(\log^2(2H)))\) random bits per rule.

A polynomial number of bits suffices with a small increase in
failure probability. XOR H independent functions. Each first
uses a random binary matrix with \(b=\lceil\log_2(8H^2)\rceil\)
rows to map the input bits to b bits, then looks up a fair
independent bit per address. For a fixed set of at most \(2H\)
windows, a matrix is injective there except with probability
at most \(\binom{2H}2 2^{-b}\le1/4\). If at least one matrix
is injective, condition on all the matrices and use its table
to get independent fair bits on the set. Thus replace the
per-comparison failure bound \(2^{-H/2}\) in (1) by
\(2^{-H/2}+4^{-H}\). The same additive term works before
the union bound in (3).

The [checks](test_rank_charge_hash.py) test the local periods
and extensions through binary period eight, enumerate every
assignment of bits to windows through period six, and include
an exit after more than eighty matching shifts.

## A bound at every window size

A period may be enormous relative to H. Even then with
probability at least \(1-2^{2-H/4}\),
\[
             \min\{E(X),2^{H/8}\}\le 6000 H^2 E(Y)^3.          \tag{4}
\]
In particular a large input score forces a large binary
score even when the chosen window is much shorter than
\(\log_2 P\). Use the same distribution as in (1).

Set \(N_X(0)=1\) and \(B_X(k)=N_X(k+1)-N_X(k)\). There
is a k with \(B_X(k)\ge E(X)-1\), by summing to a length
attaining the score. Put
\[
             m=\min\{B_X(k),\lfloor 2^{H/8}\rfloor\}.
\]
It suffices to show \(m\le5508H^2 E(Y)^3\). We may assume
\(m>H\), so X has no global period at most H.

First put \(a=\min(m,N_X(8H))\). Choose \(a\) distinct
\(8H\)-words. Use one extension per word of length \(11H\) without a short
period as in the exit argument above. For each pair there
is a mismatch with at least H distinct windows on one side,
as in (3). Thus except with probability \(a^2 2^{-H/2}\)
the \(a\) readings with left margin \(6H\) are different.
Then \(a\le17H E(Y)\).

If \(a=m\) this suffices, including whenever \(k<8H\).
Otherwise set \(d=k-6H\ge2H\). A branching k-word has at least
two children obtained by appending one letter. After deleting
the first \(6H\) letters, at most one child of a given parent
has a period at most H, by uniqueness of the periodic extension
of the first \(2H\) remaining letters. A parent with c children
contributes \(c-1\) to \(B_X(k)\). We can therefore choose m
distinct children without short periods after this deletion.

Among those choose a group of \(b\ge m/a\) starting with the
same \(6H\) letters, since \(N_X(6H)\le a\). Their remaining
words are distinct. Choose one occurrence of each child and
of any one sibling per child. Set offset zero just after the
common prefix. The sibling still shares the entire parent
including the prefix.

With probability at least \(1-2b^2 2^{-H/2}\) all \(b\)
child readings on \([-6H,d]\) are distinct and each differs
from its chosen sibling reading. Indeed for any comparison
we have a child without a short period on one side, so
a single mismatch chosen before drawing h suffices as before.
There are at most \(\binom b2+b\) comparisons.

Each sibling pair agrees on every window contained within the
parent. Thus its first differing bit falls among the last
\(9H\) positions. Each child reading has a branching prefix
whose length is one of at most \(9H\) values. For each length
there are at most \(18 E(Y)^2\) branching prefixes by the
[branch bound](rank-block-breaks.md#how-many-words-can-branch-at-a-given-length).
Specify the **last** branching prefix and its next bit. The
rest of the reading is forced. Thus \(b\le324H E(Y)^2\).
Multiplying by the bound on a gives the claim, since the total
failure probability is at most \(3m^2 2^{-H/2}\).
