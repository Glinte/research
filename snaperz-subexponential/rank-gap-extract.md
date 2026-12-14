# Discovering the root graph by indexed jumps

There is no need to test every output to find the
[root events](rank-gap-root.md). For \(n\ge2\), suppose an index
supplies, on request at any output t,

* the particle positions \(P(t)\),
* the most recent contact \(L_a(t)\) at each cut a through t.

Time zero is packed. The index may stop at the return p or allow
queries on the repeated trajectory through \(4^n\), keeping time
unwrapped. In the latter case the [builder](rank_gap_extract.py)
does not need p.

Write U for the number of types before pruning and M for the number
afterwards. **Theorem.** The builder takes \(O(n^2 U)\) queries and
\(\operatorname{poly}(n)U\) additional bit work. The
[alphabet bound](rank-gap-sensors.md#a-smaller-alphabet-bound-and-a-width-oracle)
gives \(M\le U\le(n-1)K\le(n-1)M\), where K counts
[retimed letters](rank-gap-leaves.md). This separates the cost of the
index from that of finding and counting all the paths. Neither M
nor the cost of constructing the index is known to be subexponential.

## Find only the increases of a minimum

Consider a parent on cut b with previous and current contacts s
and u. Its children have width b and times in \((s,u)\). Use
\(b=n,s=0\) and include the first return to find all sinks.
Write
\[
                       m(t)=\min_{a<b} L_a(t).
\]
At a time t in the search interval output exactly the cuts satisfying
\[
                         s\le L_a(t-1)<m(t).
\]
Indeed such a cut must have met at t. Every cut below b has now
met since its previous contact and b itself has remained free
when present. Conversely this is exactly the child test.

Thus only strict increases of \(\max(s,m(t))\) can produce events.
From each level probe at distances 1, 2, 4 and so on up to the
interval limit, then bisect for the first higher value. Every
increase after the first one supplies an event at a cut realizing
the old minimum. This costs \(O(n)\) probes per event plus
\(O(n)\) per interval. At the packed return the minimum increases
to p, so even a probe past p cannot skip the return. Finish all
simultaneous events there and stop. All probes are at most \(2p\).

## Share whole child lists

Process widths in descending order. Each new type retains a
representative tick from the search that found it. The
[isolated child rule](rank-gap-root.md#all-incoming-edges-can-be-read-on-one-isolated-cycle)
makes one representative sufficient. Every event leads to a sink,
so the descending pass finds all types, including those with no
cut-one descendant.

When \(s=u-1\) the list is empty. Otherwise the **first b positions
at u** suffice as a key for the entire ordered child list. Indeed
the stationary right head in the gap is at \(q=P_b(u)+1\). On the
autonomous b-particle orbit the gap is the whole strict excursion
of its last position below \(q-1\) just before this closing row.
The autonomous row at s is recovered too, so contacts exactly at
s are available. This determines all the tests above, including
the order of ties.

Conversely, fix a child of width b and a height \(q-1\). Its row
inside that strict excursion fixes the unique next closing row
on this same orbit. The height is between 1 and \(b-1\), so the
child appears in at most \(b-1\) stored lists. Each appears at
most once per list by the child rule. Hence the total list length
is \(O(nU)\), proving the query bound. Balanced dictionaries suffice
for the bit bound since all labels and times use polynomially many
bits and so does \(\log U\).

Prune once per shared list in increasing width. Sum parent counts
into lists and distribute each sum once in descending child width.
This takes \(O(nM)\) additions after pruning. The
[laminar representation](rank-gap-root.md#a-linear-representation-of-all-edge-sets)
allows further compression. Sum the counts at cut one for p and
use one midpoint query when p is even for the pulse correction.

## Two indices from n alone

Let \(H_j(t)\) be the last positive output at site j through t,
defaulting to zero. Then
\[
               L_a(t)=\min_{P_a(t)\le j\le P_{a+1}(t)} H_j(t).
\]
On a contact both endpoints are occupied and there is no interior
site. Otherwise the right position q has stayed fixed since the
last contact. The left particle was at \(q-1\) there, since it
can retreat at most one per tick. It has since visited every
intervening site down to its current position. Site \(q-1\) has
remained empty. This also follows from the
[activation identity](carry-return-activation.md#the-particle-and-site-ranges).

* `Merged` augments [merge powers](rank-merge.md) with last
  positive times. All probes together cost \(\operatorname{poly}(n)(1+J)\)
  bit work, including graph discovery. Each new committed frame
  is still charged to an actual join before the enclosing horizon.
  No proper range can stay isolated across the packed seam and no
  first complete cover can extend past that seam. The repeated lap
  therefore adds no new endpoint types. Certified reads have
  polynomial cost and \(U\le(n-1)J\).
* `Sites` builds the [separate inverse grammars](local-history.md)
  first, which also gives p. Store the leading zero count of every
  support node. At \(0<t<p\) read each occupancy at zero-based
  offset \(p-t-1\). Subtract the initial zero run of the support
  suffix there from t to get its last positive time. This uses
  one descent per grammar. The boundary rows are known directly.
  Total work is \(\operatorname{poly}(n,D)+\operatorname{poly}(n)M\).

## Measurements

The first index produced the following counts. Probes count distinct
requested times. They exclude work inside the index. Stored entries
and edges refer to the pruned graph.

| n | p | M | Stored entries | Edges | Probes |
|---:|---:|---:|---:|---:|---:|
| 25 | 3753 | 239 | 236 | 992 | 642 |
| 31 | 115318 | 1785 | 1634 | 21183 | 11215 |
| 35 | 201661 | 2538 | 2548 | 30805 | 17304 |
| 50 | 439822 | 4862 | 5682 | 67573 | 41512 |
| 69 | 1125011 | 8821 | 10022 | 116128 | 77031 |

The [tests](rank_gap_extract_tests.py) compare both indices against
every output through width 19 and every vertex, list and count of
the merge construction against literal scans through width 22.

    python3 rank_gap_extract.py 25 31 35 50 69
    python3 -m unittest rank_gap_extract_tests
