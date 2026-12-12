# Counting fixed states by adjacent particle windows

For a supplied sweep duration p>=1, the [particle block algorithm](arch_blocks.py)
counts **all** width-n Catalan states fixed by A^p in

    O((12/5)^p poly(n,p))

bit operations including construction. It returns counts separately for
erodible states and for silent states (terminal permanently zero), as
well as the total. The bound is computer assisted, using a fixed
[integer certificate](arch_bound.cpp). The previous [particle
bound](particle-contact-transfer.md) was 8^p times a polynomial and
required erodibility. This gives another subexponential counting regime
when p=o(n). A supplied duration is an input to this algorithm. The
canonical period is unknown and at least 2n-2, so the bound does not
resolve that problem.

## 1. Each spatial block needs one extra label

Use the [particle rule](particle-arch.md) with the absolute height
H(t)=rank minus zero-based position. At a given time the letters
U,D increase or decrease H by one, and F,J leave H unchanged.
J forces a join to the next particle, D forces separation and U,F
allow both. The first particle is F^p at height one. No J is
allowed at the last particle. For adjacent particles with heights
H,K put b=H(t)-K(t). Reject b=-1 under D and b>=0 under J.
Let d=b+H(t+1)-H(t). The only possible next-particle letters and
updated differences are

| d | Letter | New difference |
| --- | --- | ---: |
| >=1 | F | d |
| 0 | U | -1 |
| -1 | D | 0 |
| -1 | J | -1 |

The proof of this table only uses the two neighboring gaps.

If K is nonconstant, its minimum occurs at the end of a D, where
K equals H. Also K<=H+1 everywhere. Hence

    min K - min H is 0 or 1.

Start the proposed pair where H is minimal, so b starts at 0 or -1.
Require closure of b and at least one D. This suffices, since the
new minimum cannot fall below the old one. Store the letter word
normalized to start at a minimum up to rotation. Each relative phase
of K is counted separately even when it yields the same normalized
word. The difference b is uniquely determined by the two aligned
words whenever K has a D. Simultaneous time shifts biject the
continuations, so this normalization preserves time-zero counts.

If K is constant then d may never equal zero. As successive values
differ by at most one, the word must be all J or all F. All J forces
another constant joined particle at every step to the right, and
cannot reach the boundary. All F requires a source without J and a
new height in 1..min H-1. Thus it can follow the end of a block at
any strictly lower minimum.

## 2. A scalar series

Start at F^p and use only nonconstant targets, ending anywhere
without a J. Let B(x,y) count these paths with x per particle
(including the first) and y per unit of increase in minimum. A
singleton contributes x. This is a rational series obtained from a
finite matrix with labels x and xy.

Let L(x,y) count nonempty complete histories with x per particle
and y to the power final minimum minus one. The last block either
starts the word or follows a nonempty prefix ending without J.
If that prefix ends with exponent h, the block can begin at every
exponent 0 through h-1. It follows that

    L(x,y) = B(x,y) (1 + (L(x,1)-L(x,y))/(1-y)).

In particular the total series Y=1+L(x,1) is the unique solution

    Y = 1 + B(x,Y).

Indeed substitute the unique y=1+O(x) with y=1+B(x,y) after
clearing 1-y. The coefficient of L(x,y) vanishes, and cancellation
of B(x,y) gives y=Y. Each coefficient of B in x is a polynomial
in y, so substitution is legitimate.

This agrees with the [permanent zero decomposition](periodic-tree.md).
Inside one block every particle except the initial one is
nonconstant. An additional F^p would put the next particle at a
fixed position at least two past the left particle at all times,
leaving an intervening permanent zero. Conversely such a zero
separates the particles on its two sides, and the first particle
after it has fixed position. For a block of m particles with
exponent h, the largest position ever reached is m-1-h. Appending
a single permanent zero produces block degree h.

By [prefix contacts](periodic-contact-transfer.md) the erodible series
is E=1+B(x,0). A state is silent exactly when the last particle
has minimum at least two. Counting the empty word in every class,
the silent series is Y-L(x,0)=Y/E. Equivalently a width-c silent
prefix followed by an erodible suffix is precisely a state with
surviving width c. Thus one computation gives the complete surviving
width histogram by coefficientwise convolution at the requested
width.

## 3. A finite bound on possible aligned pairs

Fix m=13. On words of m letters use the same local table for a
finite time interval. No closure is required. Try all starting
differences from -1 to m+1. A larger value behaves just like m+1
since d stays positive, with any J rejected. The last trial matters
for D^m followed by F^m.

Start at F^m. Compute reachable words and retain those that can
reach a word without J. Every length-m time window of a successful
history supplies a path here. Call the resulting edges allowed pairs.
Construct a second graph with an edge for each such pair of words,
from its first m-1 aligned letters to its last m-1 aligned letters.
The matrix M counts edges. The certificate gives

    931505 reachable words, 438285 successful words,
    515895 overlap vertices, 1206477 overlap edges,
    5 M^30 1 <= 12 M^29 1     entrywise.

The final maximum entry of M^30 1 is 891357939388. All arithmetic
has explicit overflow checks. Multiplying the inequality by further
powers of M proves the walk count bound O((12/5)^p). Each aligned
length-p pair passing all **linear** windows is given by a walk of
p-m+1 edges for p>=m. Omitting wraparound checks is harmless for
this upper bound. The finitely many smaller p fit in the constant.

## 4. Paying for unsuccessful searches

For each source rotate once to its chosen minimum. For either
initial difference, make a layered graph over time t=0..p. Keep
the current b, the flag for having seen D, and the last at most
m-1 target letters. Only O(p) differences can occur. Reject
forbidden windows, and before enumerating paths delete nodes with
no continuation to a valid closure. This costs poly(p) per source
since m is fixed. Each remaining path gives a complete pair covered
by the preceding bound. Enumeration therefore costs poly(p) per
output pair, including normalization. Every source other than the
initial one is itself a target of some retained edge. Repeating
this process only for new sources charges the full search to the
same bound.

For counts through width n, track the exponent as one additional
index in 0..n. Partial paths of length n have at most O(np) bits
of multiplicity, even by the crude bound of 4^p choices per rank.
The subsequent series arithmetic takes polynomial bit work in n,p.
One can implement dictionaries by ordered trees for deterministic
bounds. The Python version uses hashed dictionaries and smaller
windows at short durations. Its cutoff is fixed.

## Reproduction

    g++ -O3 -std=c++17 arch_bound.cpp -o /tmp/arch-bound
    /tmp/arch-bound
    python -m unittest test_arch_blocks

The tests use direct Catalan sweeps through width nine, the independent
cell transfer through width fifty at p<=7, and several window lengths
against the unfiltered particle search.

```python
from arch_blocks import blocks, counts

all_fixed, erodible, silent = counts(blocks(13, 30))
assert all_fixed[12] == 884
```
