# Three separations between sufficient bounds

Suppose we want to prove a subexponential bound on the time
to count the packed period. How much does it matter which
record we try to compress? Even the choice between adding a
single bit to a collision label and keeping a separate list
of gaps can matter exponentially on open strips.

## Implications on packed laps

Write a score for a collection of words by maximizing the
number of distinct nonwrapping length-k factors divided by k
over the words and positive k, with minimum one. Compare
these four sufficient conditions, in order.

1. Bound the [neighboring pair score](rank-local-pairs.md)
   for the two collision bits \(A=LS,C=SU\) at each site.
2. Bound the [single edge score B](rank-flux-blocks.md).
3. Bound the [first-hit score W](rank-flux-waits.md) and
   the full [retained gap score F](rank-multiple-gaps.md).
4. Bound W and the [arithmetic scanner scale](rank-disjoint.md)
   on those retained gaps.

Each line has its parameters bounded by a polynomial in n
and the preceding line's parameters, for genuine packed
laps. The first line gives small grammars for \((S,U,A)\)
by the neighboring pair theorem. From this word the B
labels are a finite scan. At a positive run of S with
some ticks before its first hit, count discharges up to
two and remember the initial U. Silence here is equivalent
to U absent throughout the run. Indeed with initial U zero
a pile above one would send positively on the first tick.
The length-one test for the hit run needs just one tick
of lookahead. All other runs need no label. The block
theorem then bounds W and F by n and B. Finally the
scanner scale is at most the ceiling of F.

We do not know which implications reverse on packed laps.
For each successive pair of lines, the following strips
have **bounded** parameters on the later line and a score
\(\Omega(2^k)\) on the earlier one. Here k indexes the
construction. The number of sites is fixed at eleven and
the tick count is \(\Theta(4^k)\). Count nonwrapping factors
from the initial piece boundary on the local strip clock.
These statements concern
scores on local histories. They give no time lower bound
for the counter.

## Six pieces on the same clock

Use 256 ticks per piece on sites \(-6,\ldots,4\). Take
the four [moving singleton pieces](rank-positive-strip.md)
\(M_{x,y}\) with move bit x and change bit y, and the two
[gap pieces](rank-gap-strip.md) \(G_y\) with hidden bit
zero and transfer bit y. Each has two long visible episodes
at the center with multiple discharges. Their first-hit
letters, and the two gaps starting at those episodes, are

| Piece | Silent hits between runs | W labels | B labels | Successive \((H,T)\) |
|---|---|---|---|---|
| \(M_{x,y}\) | Two at positions depending on x | 3, 3 | 3, 3 | \((1,0),(0,0)\) |
| \(G_0\) | None | 3, 3 | 3, 3 | \((0,0),(0,0)\) |
| \(G_1\) | None | 3, 3 | 3, 5 | \((0,1),(0,0)\) |

The two silent hits are ordinary ones. In M the right
collisions distinguish y even though both initial right
bits are zero. In \(G_1\) the first drop sends positively
and the second episode sees initial right support.

The [finite check](rank-flux-separation.py) uses the local,
parity, surplus and reflection checks of the gap construction
on **all 36 ordered joins**. Every piece has the same
reflection clock and the same required discharge prefixes.
Thus any palindrome of the six pieces obeys the local rules
and both reflections. Each still fails to extend to the left
by the [predecessor obstruction](rank-positive-strip.md#why-the-open-boundary-matters).

The strictly left columns depend only on singleton placement
(none or one of two choices). The strictly right columns
depend only on the right pattern (unchanged, changed in M,
or positive transfer in G). At site one this applies to
the pile, A and U, which suffice for every reading here.
The extra left bit on empty ticks is immaterial.

A periodic sequence of fixed-size groups with one exceptional
group per period gives bounded score. At length t the factors
wholly in the repeated background have boundedly many phases.
All other factors can be specified by the offset of an
exceptional group, with \(O(t)\) choices. This still holds
for a reading using bounded context or emitting a bounded
variable number of letters per group. If the background
emits nothing the output simply repeats the exceptional
block. In these pieces every column has both occupied and
empty ticks. Taking the visible subsequence for gaps also
works if a background group has no visible episode, since
then only exceptional groups supply visible endpoints.
Cutting a finite word from the periodic sequence, rotating
it, or dropping the last gap adds at most \(O(t)\) factors.

## Neighboring pairs versus B

Let \(p=2^k+1,\ q=p+2,\ N=pq\) for \(k\ge1\). These
moduli are coprime. Use N groups centered at zero with
\[
           x_i=[p\mid i],\qquad y_i=[q\mid i].
\]
First use one \(M_{x_i,y_i}\) per group. The central B
word depends only on x, and every other B word sees at
most one sequence. The central pair distinguishes all
four groups. Every q consecutive groups reveal both
starting residues from the positions of the ones.
Hence the pair score is at least
\[
                         (N-q+1)/(256q).
\]

## B versus W and the full gap list

With the same indices take the palindrome of groups
\[
                  M_{x_i,0}\quad G_{y_i}\quad M_{x_i,0}.
\]
At the center W depends only on x and the **entire**
retained gap list depends only on y. All other sites
still see at most one sequence. Hence W and F are bounded.
The center B word distinguishes both bits by reading the
moving hits in the first piece and the second label in
the middle piece. Its score is at least
\[
                         (N-q+1)/(768q).
\]
Here the extra cost is due to the alignment of the new
label with the moving hits, even though the gap list by
itself is simple.

## The full gap list versus the scanner

Now take indices \(-pq,\ldots,pq\) and put
\[
             x_i=[2p\mid i],\qquad y_i=[i\equiv q\pmod{2q}].
\]
The two indicators never meet by parity. Use \(M_{0,0}\)
if x is one and \(G_{y_i}\) otherwise. This is again a
palindrome. At the center W sees only x. All other sites
have bounded W and F as before.

At the center the gaps read \((x_i,y_i),(0,0)\) per piece.
Each bit has its ones on a single arithmetic progression
with step \(4p\) or \(4q\). Thus the scanner succeeds at
scale one there. Yet \(2q\) successive pieces distinguish
every starting index modulo \(2pq\) by the two residues.
Omit the last piece to avoid using the final outgoing gap.
This gives a full gap score at least
\[
                         (2pq-2q+1)/(4q).
\]

Run the checker with `python3 rank-flux-separation.py`.
Besides the join and reading checks it counts distinct
aligned factors for \(1\le k\le7\), including the closing
gap in the cyclic examples.
