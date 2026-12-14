# A common band of separated charge patterns

Use inverse time on the packed lap with periodic indexing. Let
\(K=2n\) and let \(P_i\) be the mass strictly before site i.
At site i read the [signed charge](rank-clock-charges.md)
\(u_i=b-h\) on each transition into a run, zero otherwise.
Here h is the birth pile and b the eventual number of collisions
from the left. For a fixed nonzero integer a consider just the bit
\[
                        Z_{i,a}=[u_i=a].
\]
Write \(N(W,k)\) for the number of distinct cyclic k-factors.

**Short words.** The following two conditions are equivalent.

* \(\max_i N(P_i,K+1)=\exp(o(n))\).
* For every **fixed** nonzero integer a,
  \(\max_i N(Z_{i,a},K)=\exp(o(n))\).

In the second condition it suffices to allow, for each fixed a
and each fixed \(\epsilon>0\), up to \(o(n)\) exceptional sites
with count above \(2^{\epsilon n}\). No uniformity in a is needed.
The first condition also controls all ordinary interval totals
at that length by subtraction. This addresses the
[short history bound](rank-block-anchor.md). Longer factors
still need separate control for the counting problem.

Here is a stronger necessary pattern if the first condition
fails. Suppose at some cut h there are at least \(2^{\epsilon n}\)
different \((K+1)\)-words of \(P_h\), for fixed \(\epsilon>0\).
For all sufficiently large such n there are constants
\(\delta,c,\rho>0\) and an integer H depending only on
\(\epsilon\), with the following properties.

* There is a band of at least \(\delta n\) consecutive receiving
  sites and a fixed set of marked sites in it. The band is
  immediately left of h with **at least one mark in every
  seven consecutive sites**, or immediately right of h with
  **every site marked**.
* At every marked site i fix one value \(0<|a_i|\le H\).
  There is **one list** of at least \(2^{cn}\) starts. The
  initial physical row on the band is the same at all starts.
  Every selected K-word of \(Z_{i,a_i}\) contains at least
  \(\rho n\) zeros and at least \(\rho n\) ones.
* For every such word at one start, compare with the K-word
  of **any single charge history** at any site, starting
  within \(2^{cn}\) ticks of any **other** selected start.
  Map the latter word to bits by any function on its alphabet,
  and optionally reverse it. The two binary words have no
  common subsequence of length \(K-\lfloor\rho n\rfloor\).
  In particular even the best alignment after deleting this
  many bits on each side fails. The neighborhoods can be
  taken pairwise disjoint.

Thus a high short count requires many different timings of
a particular small charge at each of linearly many sites,
even after allowing errors and changes in the other charges.
The [release condition](rank-native-boundaries.md)
counts events regardless of whether their patterns repeat.

## A strip costs eight charge words

Take \(0\le l\le h<r\le n\), using \(l=0\) or \(l\ge7\).
For each starting tick the following data suffice for
the next \(K+1\) values of \(P_h\).

1. Give the K-words of the seven charges ending at l, and
   the K-word of \(u_r\). Omit the seven at the left exterior
   and the single word at the right exterior.
2. Give the initial masses and counts on the seven sites,
   if used. Also give the starting list \(x_l,\ldots,x_{r-1}\)
   and, for \(r<n\), the starting count \(y_r\).

Indeed the [seven-site theorem](rank-clock-charges.md)
determines \(P_l\) throughout, hence also the incoming flux.
At \(l=0\) both are zero. With \(u_r\) we can apply the
[adjusted strip recurrence](rank-prefix-input.md#exact-evolution-on-a-strip).
At \(r=n\) just use zero outgoing flux and the physical strip.
The initial lists cost at most
\[
                 (n+1)^{14}\binom{n+r-l+1}{r-l+1}               \tag{1}
\]
choices, since the strip including the adjusted terminal has
total at most n. The same proof works at arbitrary lengths.
Thus for a cover by strips of width \(o(n)\), subexponential
**joint factor ratios of these at most eight charges per
strip** suffice for the [site counter](local-history.md).
In this last statement the strip calculation supplies every
physical pile, and all lengths are required.

Conversely, a \((K+1)\)-word of \(P_i\) determines the K-word
of \(u_i\) up to at most \(n+1\) choices. Take consecutive differences to get the
incoming flux. After each positive transfer h there are zero
or more zero fluxes and b consecutive negative fluxes. Only
the final such b can be clipped or unobserved. This proves
one direction of the equivalence.

## Ignoring large charges

On any K consecutive ticks we have
\[
                 \sum |u_i|\le 2(K+n)=6n.                       \tag{2}
\]
The birth piles sum to at most \(K+n\) by telescoping the
fluxes, which are bounded below by \(-1\). The collision
counts sum to at most \(K+n\) since only the final run
can contribute collisions past the end, and it has at most n.

Put \(Q=2^{\epsilon n/128}\). Choose H large enough, fixed
as n varies, that once all bits for \(0<|a|\le H\) are
given, at most Q full charge words remain possible.
Indeed at most \(6n/H\) positions carry omitted charges.
For b such positions bound their number of decorations by
\[
                      \binom Kb 2^b\binom{6n}b.
\]
Use positions, signs and positive magnitudes of total at most
\(6n\). Summing costs \(2^{O(n\log H/H)}\).

## Frequent binary words

Choose one starting tick per distinct target word of \(P_h\).
There are \(S\ge Q^{128}\) starts. Set \(D=Q^{1/(2H)}\).
At each start consider every charge word within
\(\lfloor D\rfloor\) ticks at any site. By (2) each has
only \(O(\sqrt n)\) distinct letters, since using d different
nonzero integers costs \(\Omega(d^2)\) total magnitude.
Thus allowing every binary mapping and both orientations costs
only \(2^{O(\sqrt n)}\) per word.

Choose \(\rho>0\) so small that for \(b=\lfloor\rho n\rfloor\)
\[
                           \binom Kb^2 2^b\le D.
\]
This bounds the number of binary words sharing a subsequence
of length \(K-b\) with any given binary K-word. Choose deleted
positions in each and fill the new bits. Each start therefore
accounts for at most \(D^3\) binary words including all sites,
shifts, recodings and these deletions, for large n.

Call a binary word frequent if accounted for at \(S/D^5\)
or more starts. There are at most \(D^8\) frequent words.
A site is easy at a start if all its \(2H\) indicated binary
words are frequent. Its full charge word then belongs to a
fixed list of at most
\[
                             (D^8)^{2H} Q=Q^9
\]
words. At a site which is not easy choose any one of the
infrequent indicators. It must have more than b zeros and
more than b ones, by comparison with the two constant maps.

## Fixing the sites and the starts

Let \(m=\lfloor\delta_0 n\rfloor\) for a sufficiently small
positive constant \(\delta_0\). Use all l from \(h-m\) through
\(h-1\) if \(h-m\ge7\), otherwise use just 0. Use all r from
\(h+1\) through \(h+m\) if \(h+m<n\), otherwise use just n.
Choose \(\delta_0\) small enough that (1) is at most Q
for all these pairs.

For a fixed pair at most \(Q^{73}\) starts have all required
sites easy. This follows by the eight-word calculation, since
target factors distinguish the starts. Discard these starts
over all pairs. At least \(S/2\) remain. At each remaining
start either every left choice has an infrequent indicator
somewhere among its seven sites, or every right choice has
one at that site. A vacuous exterior input always qualifies
as easy, so the resulting band has length m or \(m+6\).

Choose one of these alternatives, a set of marks and the
infrequent indicators at the marks. By making \(\delta_0\)
smaller if necessary, the number of possibilities for these
choices **and the physical starting row on the band** is at most
\[
               2(2H+1)^{m+6}\binom{n+m+6}{m+6}\le D.
\]
Keep a common choice on at least \(S/(2D)\) starts.

Draw an arrow from each retained start to any other whose
neighborhood accounts for one of its chosen words. Also draw
arrows to starts within cyclic distance \(4D\). Outdegree
is at most \(nS/D^5+8D+1\). In the underlying undirected graph
every induced subgraph has average degree at most twice this.
Greedily choosing a minimum-degree vertex and deleting its
neighbors along with it leaves an independent set of at least
\(D^2\) selected vertices for sufficiently large n. This gives
the stated constants after decreasing c and taking
\(\delta=\delta_0/2\).

Finally every marked indicator has distinct K-words on all
selected starts. At least a linear number of the marks share
one of the \(2H\) values. On an infinite subsequence that
value can be fixed. This proves the claimed equivalence,
including the exception allowance.
