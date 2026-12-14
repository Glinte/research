# Counting with sparse disagreements between repeated collision histories

Take the inverse packed lap, from the initial root through the tick
before the return. Let D be the largest factor ratio of any site's
pair of collision masks, with a minimum of one. The factor ratio
counts distinct length-k substrings divided by k, without wrapping.
There is an all-width bound
\[
                  \operatorname{poly}(n,D,1+A)
\]
on the bit work of computing the packed period, midpoint bit and
pulse count **from n alone**. The parameter A measures how densely
a repeated sequence of collision records can have ambiguous
backward readings. It needs no pile sizes or extra support bits.
At width 47 it is four on a lap of 21,589,350 ticks. The growth
of D and A remains open. The [two-mask theorem](rank-local-pairs.md)
removes A from the cost bound without estimating its growth.

## A test on two masks

For each site j from 1 through n−2, with L, S and U the three
support bits around j, use the two masks \(B=LS, C=SU\).
Number the runs of B ones from zero, in time order. Give run i
the name \(P_i=(w_i,b_i)\), where b is its length and w is the
string of C bits in the preceding gap of B zeros. Include any
trailing zeros of B in the first gap. The B run itself has C
word \(1^{b_i-1}0\). For r runs form the binary word V by
\[
   T_i=\begin{cases}
        \text{last bit of }w_i & \text{if }w_i\text{ contains a one},\\
        [b_i=1] & \text{otherwise},
       \end{cases}
   \qquad V_i=T_{r-1-i}.
\]
This is a reversal of a letter projection of P.

For each power of two k use centers i with \([i-k,i+k)\) inside
the record list. The following windows and distances count runs.

1. Keep a center if **both** its P and V windows fail to have
   period two. This discards constant windows too.
2. Mark a kept center if another kept center has the same P
   window and the opposite V bit at the center.
3. Count marked centers in any k consecutive positions. A is the
   maximum count over positions, scales and sites, or zero if none.

In particular, an isolated ambiguity can persist at arbitrarily
large scales for a cost of one if no other mark is nearby. The
number of marks over an entire lap need not be small.

## A counting lemma for two words

Let P and V be arbitrary equal-length words with binary
concatenation grammars of size at most g apiece. Use the same
test, allowing different V letters in step 2 for a larger alphabet.
The factor ratio of the joint word is
\[
                           O(g^3(1+A)).
\]
No assumption on how V was obtained is needed here.

Take a dyadic length m and use the test at \(k=2m\). Factors of
length m in either word number at most \(gm\) by descending to a
grammar seam. A factor with period two has at most \(g^2\) choices
from its first two letters, with the length-one case immediate.
Thus all joint factors having either such projection cost at most
\(2g^3m\). Set aside the \(O(m)\) starts too close to either end
for the following margins.

Group the remaining factors by their P block in coordinates
\([-3m,4m)\) relative to the start. There are at most \(7gm\)
groups. Within one group consider the V blocks in \([-m,2m)\).
They can vary only on a common set H of at most \(2A\) coordinates.
Indeed, for each coordinate h in that range its radius-k window
contains the central m letters and lies inside the enlarged P range.
Each occurrence is kept, since each central factor fails period two
in both words. Variation at h therefore marks h at **every**
occurrence. Two intervals of length k cover the range of h.

In V descend to the lowest rule containing the block of length
\(3m\). The seam is strictly inside the block. Group occurrences
by that rule and by bins of m consecutive possible starting offsets
of the central factor in it. There are at most \(4g\) such groups
for each P block. Within one, write X for the rule word and F for
the set of central offsets. All differences in F have magnitude
less than m.

**Shift argument.** If \(|F|>2|H|\), all central V factors here
are identical. For offsets s and t in F and \(0\le h<m\), choose
u in F so that
\[
                         h+s-u,\quad h+t-u
\]
both avoid H. They lie in \([-m,2m)\), and each excludes at most
\(|H|\) choices of u. At the first coordinate use equality of the
copies at u and t. At the second use equality at s and u. This gives
\[
                     X(h+s)=X(h+s-u+t)=X(h+t).
\]
Otherwise at most \(2|H|\) factors occur by counting offsets. In
particular there is a linear cost in the number of ambiguous
coordinates even when different copies vary on different subsets.

Multiplying gives the claim for m. For an arbitrary length extend
one occurrence of each distinct word to the next power of two,
paying at most that many starts near the end. This proves the lemma.
One can also discard any windows having a period at most Q in either
word at the price of a polynomial factor in Q. Indeed a length-m
factor of period q at most m is determined by its length-q prefix,
of which there are at most gq, and small m can be paid directly.

## From the joint record to the period

By the [factor bound](local-history.md#4-bounding-the-number-of-phrases)
the masks have grammars of size polynomial in n and D. The same
holds for P. Split the mask grammar at starts of B runs, keeping
the unfinished pieces of each rule and a list of completed blocks.
At most one new block is completed per join. Neighboring blocks
supply the preceding gap w and current length b together, with the
cyclic seam handled separately. Equivalently, one can split at the
ends of B runs, recognizable directly by \((B,C)=(1,0)\).
There are polynomially many names and each w has a polynomial-size
grammar as a slice. Reversal and projection supply V. The lemma
and the factor bound therefore give a joint grammar of P and V
of size polynomial in \(n,D,1+A\).

Let \(\eta_i\) indicate that the center sends a positive amount
to its right at the final tick of the i-th B run. The [transfer
difference](rank-gain.md#a-difference-from-two-readings-of-the-same-word)
on the packed lap gives
\[
                        \eta_i-\eta_{i-1}=T_i-V_i.
\]
A two-state scan from the true cyclic initial bit supplies the
transfer marks jointly with P. This is a size argument on the
actual words, so the bit need not be found in advance. Expand each
name back to its gap and B run with the mark at its end, rotating
to the original origin. The [transfer decoder](rank-gain.md#resolving-marks-with-transfers-in-the-preceding-column)
now gives the needed bits at the following site's long gaps. Site
one has support equal to its left mask. This gives the stated
bound by the existing counter, including discovery of its histories.

## Packed checks

The [scanner](rank-ambiguity.cpp) computes the score by assigning
equal names to equal windows with two stable counting sorts at
each doubling. It checks the transfer difference at every run.
The optional direct check compares every window to the other
windows. Early stopping requires that even before discarding
periodic windows no conflict remains. Larger equal windows would
have equal smaller windows at the same centers.

    g++ -std=c++17 -Wall -Wextra -pedantic -O3 rank-ambiguity.cpp -o /tmp/amb
    /tmp/amb --check $(seq 2 29)
    /tmp/amb $(seq 30 47) 51
    /tmp/amb --all 37 43 47

The filtered score vanishes through width 40. Sites and run indices
are zero-based. The witness column gives the start of the k positions
used to attain A. The final column retains periodic windows throughout.

| Width | A | Site | k | Witness | Unfiltered |
|---:|---:|---:|---:|---:|---:|
| 37 | 0 | – | – | – | 4 |
| 41 | 1 | 30 | 2 | 5200 | 2 |
| 43 | 2 | 24 | 2 | 44045 | 4 |
| 45 | 1 | 24 | 2 | 1479 | 2 |
| 47 | 4 | 24 | 8 | 632825 | 128 |

At width 47, site 37, the unfiltered score reaches 128 starting at
run 84547 at scale 128. Its central P window alternates two names.
The working theorem charges such factors via their period. The scan
itself enumerates the lap and is only a way to measure the bound.

At width 51 the filtered score is five, witnessed at site 34
with k equal to eight starting at run 461812. Some marks persist
up to k equal to 32. This illustrates the difference between the
local count and the maximum scale with any ambiguity.
