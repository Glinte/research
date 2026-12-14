# Paying for a discharge flag only where both readings vary

At all widths we can omit a multiple-discharge flag even
when the flag itself varies and the receiving site cannot
locally recover it. The [counter](rank_flux_multi.py)
checks the last discharge by grouping episodes with the
same visible schedule. Within each group, it suffices for
**either** side of the check to be constant.

## Score and theorem

Use the [first-hit notation](rank-flux-tokens.md) on the
packed lap in inverse time. At each receiving site keep
the incoming collision word A. On the first hit of each
run include \(u,Q,W\).

* An occupied episode starts with pile h, takes a ticks
  to reach the first hit and finishes with b hits.
  Its duration is \(m=a+b\).
* The right support is u at birth and T immediately after
  the episode. T equals the next u, taking the last T as
  zero at the root.
* Let \(V=[h>1]\lor u\), \(Q=V[m>1]\), \(W=V[a+h>1]\).
  A discharge is an occupied tick without right support.
  Let I denote a visible episode with multiple discharges.
  Then \(V=Q\lor W,\ Q=I\lor u,\ W=I\lor T\). Hence only
  episodes with **both u and T one** can have unknown I.

Use two schedules starting at the packed root, without
wrapping around the return.

1. For all visible episodes in order take \((m,z,u,T)\)
   where z counts ticks from the preceding visible end
   to this birth, omitting both endpoints. Count all
   ticks before the first visible birth for its z.
2. On the subsequence with Q one take \((m,Z,u)\) with
   Z counting intervening ticks since the preceding Q end.
   This includes intervening visible singletons. Give the
   first Q a special value \(Z=-1\).

At a visible episode the **key** consists of this episode's
entry on each schedule and up to r entries on either side
on that schedule. Take an empty second key when Q is zero.
Also include the index in the visible list modulo s,
where s is a power of two including one.
An episode is ambiguous if among the occurrences of its key
at this site there are both distinct a values and distinct
I values. The witnesses may be different pairs of episodes.

Add just one bit to the first-hit label. Set it to I on
ambiguous episodes with \(u=T=1\), and zero otherwise.
Write \(B_{r,s}\) for the largest number of distinct nonwrapping
length-k factors divided by k over these individual labelled
words and positive k, with minimum one.

**Theorem.** From n alone MultiVisible counts the packed
period, midpoint bit and physical pulses in deterministic
\(\operatorname{poly}(n,r,s,B_{r,s})\) bit work for every
nonnegative integer radius r and such s. The algorithm
needs no advance knowledge of either parameter, the
schedules, or the ambiguous keys.

In particular with s one it would suffice to bound the unaugmented
\((u,Q,W)\) score and the first radius with **no** ambiguous
\(u=T=1\) episode by \(\exp(o(n))\). The latter radius is
at most the length of the visible list, which need not be
small. Neither required growth bound is established here.

## A check on separately compressed words

On the list of completed visible episodes let l count
discharges, \(\gamma_i\) count the right hits immediately
before discharge i, and \(q_l\) be the proposed final amount.
The [last-discharge test](rank-visible.md#two-fallbacks-for-the-last-discharge)
is exactly
\[
             a I = d + q_l I,\qquad
             d=\sum_{i<l}(1+\gamma_i).
\]
For a sole discharge both sides vanish. The right reading
supplies \((I,d)\), and a separate transfer tape gives
\(q_l I\). The left reading gives a. The following check
works for arbitrary keys K used identically by both readings.

Build \((K,a)\) and \((K,I,d)\) separately by the
[budgeted pair construction](rank-visible.md#two-fallbacks-for-the-last-discharge).
List the distinct letters of each resulting grammar.
For each K there are three cases.

| Occurrences of K | Contribution X from the left | Contribution Y from the right |
|---|---:|---:|
| a constant at c | 0 | \(d-cI\) |
| a variable and I constant at e | \(ea\) | d |
| both variable | \(aI\) | d |

Only in the last case do we need to pair I with a. From
the right grammar replace I by zero outside those cases.
Pair that word with the left grammar, again within budget.
We can now check
\[
                              Y+q_lI=X
\]
by [compressed addition](additive-history.md). This is
equivalent to the required equation on **every** proposal,
since all classifications are computed on the actual
words being tested. The case split permits the nonconstant
side to change from key to key. Simply pairing all a
and I values could synchronize two unrelated histories.

Every predicted copy in a pair construction is compared
in both grammars. Exhausting the round budget yields an
inconclusive result. The ordinary verifier already checks
support, drops, amounts and unfinished episodes. The new
test runs only when its earlier last-discharge methods are
inconclusive.

## Getting the two schedules

For any offer, use only completed visible episodes for the
test. Pair the tick indicators of visibility and visible
drops. Sum the weights \(1-V\) through successive visible
drops to get z. Pair the a and b lists to get m. Read T
from the outgoing drop labels. Shift T forward one position,
prefixing zero, to get u. Use the same keys on both operands
even if a proposal is false. Any choice of common keys is
safe by the preceding argument.

To add Z, accumulate \(z+1\) at visible singletons. At
the next Q episode add the current z, output Z and reset.
Use the sentinel before the first Q. On a grammar rule
containing no Q this scan just adds a fixed amount and
emits a run of empty keys. On any rule containing a Q,
the incoming total is determined by the output Z at the
first Q and the fixed prefix within the rule, or by the
initial sentinel. There are polynomially many distinct Z
values. Every pair of successive Q positions straddles
a lowest grammar join, and that join determines the gap
across it. Thus the scan visits only polynomially many
states per rule, even across a very long run of singletons.

For radius r, augment a schedule grammar with preceding
and following lists of at most r entries. Store the first
and last r entries of each rule, skipping empty keys on
the second schedule. Pass a boundary list on either side
down the grammar, using those summaries of the sibling.
The possible boundary lists of length r are factors of
the filtered schedule. A grammar of g rules gives at most
\(O(gr)\) such factors by the seam count. Shorter lists
are boundary prefixes or suffixes. This proves polynomial
work in the grammar size and r, with radius zero handled
directly. The two augmented schedules are then paired.
Tracking the visible index modulo s takes at most s
versions of each grammar rule.
All pairings use the same round budget, so a false proposal
also takes polynomial work.

When bounding sizes on a true lap we can retain any
payload already on the input letters during all these
scans. Even on a singleton-only rule the payload can be
copied directly with an empty second key. Augmenting first
one schedule and then the other preserves the original
payload jointly with both neighborhoods.

## Why the true pairings are small

Call a grammar small if its size is polynomial in n, r,
s and \(B_{r,s}\). By [the reconstruction theorem](rank-flux-tokens.md)
the four prediction tapes and the gap check on all visible
episodes are small. The common keys are available on each
of two small readings.

* The forward visible summary gives \((z,a,b,u,T)\), using
  the initial gap from the root instead of the cyclic one.
  Thus it gives \((K,a,b)\).
* The next site's tick tape gives visible ticks and drops,
  right collisions and positive transfers by the
  [outgoing rule](rank-flux-visible.md#verifying-arbitrary-offers).
  Hence it gives \((K,I,d)\). The accumulated durations
  and interior sums introduce at most one new completed
  interval per grammar join.

All intermediate pairs in the schedule construction
follow from these readings. The remaining pairing needs
care since the retained flags on A need not be invariant
under reflection.

On the true visible list let J be I when the key is
ambiguous or when uT is zero, and zero otherwise. For
now use the full lap and the specified r. We have three
separately small pairs.

1. \((b,K)\) is from the forward summary.
2. \((K,J)\) is from the right reading. Key membership
   is a letter map for this size argument.
3. \((b,J)\) is from the input. Filter A runs by V.
   Keep b and the extra bit, substituting the known I
   at every episode where \(uT=0\).

Apply the
[three-pair lemma](rank-gap-odd.md#synchronizing-the-lengths)
to obtain J jointly with \((b,K)\). From K we can drop
the extra bits on unambiguous keys. Since K contains m,
we have \(a=m-b\). This gives the required small grammar
for the last pairing without assuming that any independently
compressed flag can be attached to a restored tick tape.

The same argument works at the next power of two above
r, as the larger keys refine the old classes. Pair 3 can
still keep the original bit and pair 2 still knows its
meaning from the enlarged key. On a prefix the last r
positions of each schedule may have shortened contexts,
at a cost of \(O(r)\) edits. A shortened context is unique
on its schedule by the number of following entries.
All other classes can only lose occurrences. Thus no new
ambiguous class needs an earlier erased flag. The same
bounds apply with the rounded radius, or with zero when
r is zero.

By the [phrase bound](local-history.md#4-bounding-the-number-of-phrases),
every required true pairing therefore completes within a
polynomial round budget. At scale L the verifier tries
radius zero and powers of two up to L, each with every
power of two modulus up to L. The original
[discovery and refinement](rank-visible.md#cost-and-checks)
doubles L after conservative rejections of true predictions.
It reaches a sufficient scale in polynomial work and
retains the original exactness guarantee.

## Measurements

The [scalar checker](rank-flux-multi.py) tries radii
\(0,1,2,4,8,\ldots\) with modulus one by default. Each
column headed by a radius counts
ambiguous episodes with \(u=T=1\), across all receiving sites.
The last column is the first tested radius with no such
episodes. The first column of counts includes all episodes
with \(u=T=1\).

| Width | Both | 0 | 1 | 2 | 4 | 8 | First clear |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 29 | 5,838 | 306 | 0 | 0 | 0 | 0 | 1 |
| 31 | 92,964 | 9,253 | 1,291 | 69 | 0 | 0 | 4 |
| 35 | 184,817 | 23,973 | 3,184 | 173 | 0 | 0 | 4 |
| 36 | 16,958 | 15 | 0 | 0 | 0 | 0 | 1 |
| 41 | 473,816 | 77,910 | 23,433 | 2,725 | 44 | 0 | 8 |
| 42 | 113,268 | 4,263 | 321 | 26 | 0 | 0 | 4 |
| 45 | 1,026,348 | 197,559 | 72,680 | 14,072 | 872 | 581 | 16 |
| 50 | 325,299 | 11,774 | 1,457 | 101 | 0 | 0 | 4 |

For example, of the 72,680 positions at width 45 and radius
one, 17,278 actually receive a positive extra bit. The other
positions have I zero. Radius four sufficed for every width
from 2 through 36. These counts give no general bound on
the radius or the factor ratios.

The [tests](test_rank_flux_multi.py) force the fallback
on all prefixes and during discovery through width 15.
They compare the packed context classes with the scalar ones
at a width-29 site, check a gap of \(2^{60}\) singletons
and exercise two independent periods alternating between
fixed-a and fixed-I contexts. At a budget of 200 rounds
that example is inconclusive with a single key per position
and passes when one neighbor on each side is included.
Changing one final amount then makes it fail.

    python3 rank-flux-multi.py
    python3 rank-flux-multi.py 41 42 45 50
    uv run --frozen pytest -q test_rank_flux_multi.py

## A strict separation on eleven open sites

The modulus can matter even at radius zero. On the
[reflected strips](rank-sole-strip.md#five-pieces) use just
the three self-reflected 90-tick pieces \(P_0,P_1,R\).
Each has four visible episodes at the center. For the
first episode the entries are

| Piece | a | b | u | T | I |
|---|---:|---:|---:|---:|---:|
| \(P_0\) | 0 | 9 | 1 | 1 | 0 |
| \(P_1\) | 5 | 4 | 1 | 1 | 0 |
| R | 5 | 4 | 1 | 1 | 1 |

All other center episodes are fixed and every episode
there has \(Q=W=1\). Set \(D_0=P_1,\ D_1=R\). For
\(p=2^k+1,\ q=p+2,\ k\ge1\), concatenate \(N=pq\)
two-piece groups. Group i, starting at index zero, is
\[
           P_{x_i}\ D_{y_i},\qquad
           x_i=[p\mid i],\quad y_i=[q\mid 2i+1].
\]
Negating the individual piece index modulo \(2N\) preserves
the type. Thus the local update, parity, surplus and
reflection checks of the original strips still hold.

The old \((u,I)\) label at the first hit and the plain A
mask together distinguish all four groups. From any q
successive groups we can recover both starting residues
and hence the group index. Therefore the central score
for those labels is at least
\[
                            (N-q+1)/(180q).
\]

In contrast, \(B_{0,8}\) is bounded by an absolute
constant. At the center the visible index modulo eight
separates the first episodes of P and D. The P slots
have fixed I, the D slots have fixed a. There is no
ambiguous position. The central labelled collision word
depends only on x. At sites strictly to the left the
whole column depends only on x, and at sites strictly
to the right it depends only on y. The incoming labels
there are obtained from periodic sequences with one
exceptional group per period by a bounded local scan
and the visible index modulo eight. Every piece has a
visible episode at every site. A starting cut affects
only boundedly many keys apart from the index. The
index repeats after at most eight periods. Within a
background stretch it is periodic with a bounded period,
and at most eight bounded exceptional regions occur per
enlarged period. Hence only \(O(t)\) distinct length-t
factors occur, by their offsets from those regions or
their bounded background phases.

The strips are open and cannot extend one more site
to the left. This separates local scores without proving
any separation for packed laps. The checker verifies the
joins and readings and counts the aligned factors through
\(k=7\). On actual packed laps, modulus eight at width 45
reduces the number of ambiguous positions at radius eight
from 581 to 73.

    python3 rank-flux-multi.py --strips
    python3 rank-flux-multi.py --modulus 8 45
