# A local test for dispensing with the wait list

Use just the marked incoming masks M of the
[positive wait theorem](rank-wait-positive.md).
At even widths these are the plain collision masks.
We give a new sufficient condition for bounding the
prediction score F by M. It compares patterns in the
two time directions with the list of gaps and durations
visible on the next edge. **No wait lengths enter the
test.** The condition applies to both parities.
The [power criterion](rank-wait-powers.md) further
restricts attention to conflicts inside long repetitions.

## Two lists seen from different edges

Use cyclic lists on the inverse packed lap. At a nonhead
site temporarily erase each positive silent wait
\(P=1,Q=0\). Include its whole duration in empty time.
Keep all ordinary episodes, even silent ones. Each
remaining positive wait has Q one. For each reduced
episode i use the following notation.
\[
 \begin{array}{ll}
 e_i &\text{preceding empty length after erasing},\\
 a_i,\ b_i,\ h_i &\text{initial wait, hit count and initial pile},\\
 R_i=e_i+a_i,\qquad R'_i=e_i+a_{i-1}.
 \end{array}
\]
The two readings of M give \((R,b,P,Q)\) and
\((R',h,P,W)\) respectively, with shifted gaps on
[reflection](rank-flux-erasure-split.md#obtain-the-two-inputs-to-the-claim).
We use \(P=[a>0]\). An ordinary episode has P zero.
W is Q in the reflected reading.

At a site with both kinds, partition the reduced list
into **blocks** of t consecutive ordinary episodes
followed by l consecutive positive waits. Both runs
are maximal and \(t,l\ge1\). Number positions in a block
from one and use \(t+l+1\) for the next block's first
position. The following letter H per block is common to
the two M readings.

1. Store t and l, then \((R_i,Q_i)\) for \(2\le i\le t\).
   Here \(R_i=R'_i\) and \(Q_i=W_{i-1}\), since both
   adjacent episodes are ordinary. Deleted waits between
   them preserve the right support.
2. Store \(b_{i-1}\) for those same i with \(R_i=1\).
   The [unit gap rule](gap-transfer.md#restrictions-from-the-preceding-cell)
   gives \(b_{i-1}=h_i\) there. No erased episode can fit
   in that gap.
3. Store the sum
   \[
        \sum_{i=t+1}^{t+l+1}R_i
        =\sum_{i=t+1}^{t+l+1} R'_i.
   \]
   The differences telescope from one ordinary episode
   to the next.

All Q bits in the block are known from H except possibly
the first one. Write \(s=Q_1\) and \(b=l+\sum_{i=2}^t Q_i\)
for the number of guaranteed Q positions in this block.
The scalar b here counts positions, distinct from the
individual hit lengths \(b_i\).

The outgoing edge gives the list C of pairs \((Z,m)\)
on Q episodes, where m is the duration and Z counts
all ticks strictly between the previous Q end and the
current Q birth. Use the P marks at the next site and
the [group rule](rank-flux-erasure.md#keep-the-visible-episodes-first).
Each block contributes \(b+s\) letters to C. Its last
episode has Q one, so the first letter contributed by
the next block follows immediately.

## A test on actual occurrences

Fix a nonnegative integer radius r. At each block take

* the list of H letters from r blocks before to r blocks
  after, including the block itself,
* the first b letters of C contributed by the block,
  with r additional C letters before and after **those b
  letters**, whether or not they belong to the same block.

All windows wrap as needed. Require that equality of
both lists for two blocks at the same site implies equality
of s. Use a single r across sites. Sites without both
kinds of episodes require no test. The windows are
monotone in r. One can also give each block its index
modulo a chosen positive f, starting at a fixed cut
common to the two M readings.

**Counting theorem.** When the test passes at r, the
prediction score satisfies \(F\le\operatorname{poly}(n,M,r+1)\).
The [window counter](rank-product-windows.md) thus takes
deterministic \(\operatorname{poly}(n,M,r+1,L,R_L)\) bit
work from n alone. One can include the block index modulo
any f in H at additional polynomial cost in f. A modulus
as large as the number of blocks makes the test vacuous.
The open question is whether a subexponential radius
and modulus suffice alongside the other counting bounds.

## Recover the block division of C

Call a grammar small if its size is polynomial in n, M,
\(r+1\) and the modulus if used. By the
[usual record operations](rank-multiple.md#three-readings)
each separate M reading has a small grammar on blocks,
with full lists in each block represented by names. H
can be adjoined to both. Taking r letters of context on
either side preserves these bounds. There are only
\(O(g(r+1))\) windows of length \(2r+1\) in a g-rule
grammar by the seam count. On each rule one may supply
the two exterior contexts, giving polynomially many
variants, and pass the requisite neighboring letters to
the children. Cyclic context can be supplied by duplicating
the word or using binary doubling for very large radii.

On C decorate each letter with its radius-r window in C.
Use the decorated substring for a whole block as a codeword.
For fixed shared H context, a shorter word of length b
cannot be a prefix of one of length \(b+1\). Such agreement
would violate the test. Equal length words with identical
letters are treated as the same symbol. The length ratio
for fixed context is at most two.

These codewords are functions of the two M readings of
blocks with the supplied context. Indeed the initial
wait of the first ordinary episode is zero. Within a
block use
\[
           a_i=a_{i-1}+R_i-R'_i\qquad (i>1).
\]
This gives all \(e_i=R_i-a_i\) and \(m_i=a_i+b_i\).
The Q positions are known on the forward reading.
Summing successive \(e_i+1\) up to each Q gives \(Z+1\)
since every intervening episode lasts one tick. Every
block emits at least one pair, so r neighboring blocks
supply enough pairs to compute every decoration.

Apply the [projection form of the prefix code theorem](rank-prefix-code.md#decoding-just-a-function-of-the-two-inputs).
The two inputs use the same H context, and the concatenated
code is the separately small decorated C. We obtain a
small grammar for H together with the codeword name at
every block. The grammar size argument requires no way
to recover the full pair of M readings from a name.

## From block names to the positive waits

Subdivide every block after each positive wait. There is
one record containing the t ordinary episodes and the
first positive wait, then \(l-1\) records consisting of
one positive wait each. At record j put
\[
             D_j=\sum R_i,\qquad D'_j=\sum R'_i,\qquad
             E_j=\sum e_i.
\]
We have D and \(D'\) separately from the M readings.
The codeword and H give E. In the first record sum all
\(Z+1\) except the last \(l-1\) pairs of the block and
subtract \(t+1\). In each remaining record E is just Z.
This expands with small grammars even if l is large.
For each block name take a slice of the Z grammar for
its tail and prepend one computed letter. Each slice
costs at most a linear number of rules in the source
grammar size.

Let \(w_j\) be the positive wait ending record j. Then
\[
      D_j=E_j+w_j,\qquad D'_j=E_j+w_{j-1},\qquad
      D_j-D'_{j+1}=E_j-E_{j+1}.
\]
Apply [addition](additive-history.md) to the last equation
and integrate the E differences from one true value.
There are only as many distinct E values as terminal
rules of its small grammar. This gives D and E together,
hence all w. If every retained episode has a positive
wait, just use single-episode records with \(E=Z\).
If no retained wait is positive the desired word is empty.

The [positive wait theorem](rank-wait-positive.md)
now gives the stated bound. This proof uses neither
unbounded induction through neighboring sites nor any
assumption about the complexity of the joint edge masks.

## Measurements

The [scalar checker](rank_wait_context.py) builds both
gap readings from the incoming mask, checks the common H
and reconstructs the list of \((Z,m)\) independently by
grouping runs on the outgoing mask. It also checks the
record additions against every positive retained wait
on sites with both kinds of episodes.

Across widths **2 through 43, 50 and 69** there are
2,144,819 blocks, of which 729,358 have s one.
Without an index, **radius one passes everywhere in this
sample**. This compares one additional block on each side
in H and one additional pair on each side in C.
At radius zero there are 568 conflicting keys. Here a key
is H and the first b pairs, counted once at a site if
it occurs with both s values. All widths with any such
key are shown.

| Width | Blocks | Conflicting keys at radius zero |
|---:|---:|---:|
| 31 | 28,403 | 4 |
| 33 | 11,219 | 2 |
| 35 | 54,345 | 9 |
| 37 | 111,949 | 29 |
| 39 | 217,253 | 84 |
| 41 | 116,757 | 32 |
| 42 | 66,688 | 2 |
| 43 | 752,084 | 318 |
| 50 | 155,876 | 21 |
| 69 | 591,570 | 67 |

At width 31 and site 25, blocks 269 and 365 both have
\(t=l=1\) and common sum three, with no internal ordinary
gaps. Their codes are respectively
\(((3,2),(1,2))\) and \(((3,2))\). The first block has
an ordinary Q of duration two while the second starts
its Q list directly with the positive wait. These are
zero-based indices, with the cyclic cut chosen by the
checker. The [tests](test_rank_wait_context.py) include
this example and compare the window implementation with
explicit prefix tests on decorated words.

    python3 rank_wait_context.py
    python3 rank_wait_context.py 37 38 39 40 41 42 43 50 69
    uv run --frozen pytest -q test_rank_wait_context.py
