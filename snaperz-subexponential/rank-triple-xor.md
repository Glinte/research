# Two unshifted binary comparisons at every width

On the inverse packed lap rooted at time zero read one bit
\(T_i(t)=[x_{i-1}(t),x_i(t),x_{i+1}(t)>0]\), meaning all
three piles are present. Include \(T_{n-1}=0\).
For \(1\le i<j<n\) score the two binary words separately,
\[
       A_{ij}(t)=T_i(t)\oplus T_j(t),\qquad
       B_{ij}(t)=T_i(t)\oplus T_j(-t).
\]
Use cyclic factor score E, the maximum of the number of
distinct k-words divided by k over positive k. This changes
the ordinary score by at most one. Reversal makes the scores
symmetric in the indices.

**Theorem.** A sufficient condition for subexponential counting
from n alone is
\[
           \mathbb E_{i<j}\log\max(E(A_{ij}),E(B_{ij}))=o(n)
                                                               \tag{1}
\]
under a uniform pair. No shifts or comparisons of a site with
itself are needed. The same test applies to odd and even widths.
Only **two distances** need the B comparison at a chosen scale.

Take \(16\le m\le n/16,\ w=m+3\). Write
\(a_{ij}=\log E(A_{ij})\), \(b_{ij}=\log E(B_{ij})\).
Use three sums over the indicated pairs, with \(d=j-i\),
\[
 \begin{split}
 H&=\sum_{i\le3m,\ d\ge m/2} a_{ij},\\
 L&=\sum_{\min_{1\le v\le3}|d-vw|\le8} a_{ij},\\
 U&=\sum_{d\in\{m,2m+9\}} b_{ij}.
 \end{split}
\]
For \(D=\max_h E(x_h)\) on the physical piles we have
\[
           \log D=O\left(m\log(2n/m)+H/m^2+(L+U)/m\right).      \tag{2}
\]
Thus all short distances can be dropped. Under (1), choose m
between \(\delta n\) and \(2\delta n\) for any sufficiently
small fixed positive \(\delta\). Each pair contributes to L
or U for boundedly many m, so some m has \(L+U=o(n)\).
Also \(H=o(n^2)\). Divide by n and send \(\delta\) to zero.
The [site counter](local-history.md) gives the claimed bit
bound. Growth of these scores on the packed orbits is open.

## A short prefix recovers any one bit stream

Fix \(a<c<z\). Suppose the ordinary A scores on the three pairs
are at most Q. Then
\[
           E(T_z)\le 2\binom{n+c}{c}\operatorname{poly}(Q).
                                                               \tag{3}
\]
Indeed \(A_{az}\oplus A_{cz}=A_{ac}\), so the joint score of
the first two words is polynomial in Q by the
[first disagreement bound](rank-birth-xor.md#two-score-rules).
Supply the initial piles at sites \(0,\ldots,c-1\) and the
support at c. At each tick these give the triple at a, even
if \(a=c-1\). The first XOR then gives the bit at z and the
second gives the bit at c. The [right boundary rule](rank-triple-stream.md#the-state)
advances the supplied prefix. Thus each simultaneous k-word
of the two XORs permits at most the initial-data factor in
(3) different k-words at z. The argument uses the one-tick
triple test throughout.

## A graph using two distances for reflection

Fix a target site h. Use temporary auxiliary sites
\(a\in[1,m]\) and \(c\in[2m+1,3m]\) with both intervals
inclusive. For \(h<8w\) choose a single right cut
\(r\in[8w,9w)\), use (3) at z equal to r and replay the
prefix from \(T_r\) and one initial row. This costs at most
\(2\binom{n+r}{r}\) more in the score.

Otherwise choose \(1\le q\le w-8\), set \(r=h+q\) and
\(f=r-3w\). Use three groups of nine sites
\[
              f+bw+u,\quad b=0,1,2,\qquad 0\le u\le8.
\]
Also use r if \(r<n\). At each used site s take **both**
\(T_s(t)\) and \(T_s(-t)\) as vertices. For each center
site s choose a left anchor i as follows.

* At \(u\ge3\) take the next group cyclically at \(u-3\).
* At \(u<3\) take the preceding group cyclically at \(u+3\).
* At s equal to r take \(i=r-m=f+2w+3\).

In every case \(|s-i|=m\) or \(2m+9\), and the four sites
from i through \(i+3\) belong to one group. They end at
or before h. Join each vertex at s to these four sites and
to r if internal, in the **same** orientation, omitting a
self-edge. Also join it to i in the **other** orientation.
Take the resulting undirected graph.

Call Q the largest score in the tests used. Apply (3) at
each used site with the same auxiliary pair. Each edge XOR
has score at most Q, up to reversal. Thus the joint score
of each edge is polynomial in \(Q,\binom{n+3m}{3m}\) by
the first disagreement bound. The ordinary edges all have
distances in L. The opposite edges are all in U.

Each vertex and its neighbors supply the inputs to the
[one-reflection strip theorem](rank-triple-stream.md)
on \([i+3,\min(r,n))\), read in the center's orientation.
They include the center's own word if r is the center.
Use initial masses and the strip row, giving at most
\(\operatorname{poly}(n)\binom{n+3w}{3w}\) choices. This
recovers both \(P_h\) and \(P_{h+1}\) since it includes
the predicted left mass. For a reflected center, obtain the
ordinary readings of each prefix by
[threshold retiming](rank-clock-waves.md#one-comparison).
A margin of \(2n+4\) on each side covers both the clock scan
and the retiming. Thus the [neighborhood lemma](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph)
bounds \(\log E(x_h)\) by \(O(m\log(2n/m)+\log Q)\).
The number of vertices is bounded independently of n and m.

Finally choose the auxiliary sites and the shift q, or the
short prefix's right cut, independently and uniformly in their
ranges. All used sites lie at least \(m/2\) above c. Each
specified pair costs probability \(O(1/m^2)\) in each
auxiliary test. In the graph a specified pair has probability
\(O(1/m)\) per test since each site moves by q. The expected
sum of all used log-scores is \(O(H/m^2+(L+U)/m)\), so some
choice has log Q at most this large. This proves (2).

The [checks](test_rank_triple_xor.py) recover an arbitrary
third stream from two masked triples across the packed seam
and verify the graph placements including the right exterior.

    python3 -m pytest -q test_rank_triple_xor.py
