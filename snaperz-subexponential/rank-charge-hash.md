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
                  N_X(k)\le(k+18H)E(Y),\qquad
                  E(X)\le 19H E(Y).                           \tag{2}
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

Consequently the number of length-k words **without** a short
period is at most \((k+6H)E(Y)\). It remains to count those
with a short period. If X has global period at most H then
(2) is immediate. Otherwise take \(k\ge3H\) and a short-periodic
k-word with period p. From one occurrence move the start
forward by p while its first \(2H\) letters keep matching the
original prefix. This must eventually fail, as unending success
would give X global period p. At the final matching start,
the length-\(3H\) word has **no** short period. Such a period
would extend the same \(2H\) letters uniquely, forcing another
match at displacement p. This exit word identifies the original
k-word by its first \(2H\) letters, so the short-periodic words
cost at most \(9H E(Y)\) more.

This proves \(N_X(k)\le(k+15H)E(Y)\) for \(k\ge3H\).
For \(k<3H\) use \(N_X(k)\le N_X(3H)\). This yields (2).
