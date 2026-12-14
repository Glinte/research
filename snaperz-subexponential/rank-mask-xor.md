# Counting from typical one-bit comparisons of collision masks

On the packed inverse lap let \(M_i(t)=[x_{i-1}(t)>0][x_i(t)>0]\)
for \(1\le i<n\), with time zero at the root. Put
\(N_i(t)=M_i(-t)\) and use cyclic k-factor counts divided by k,
maximized over positive k, as the score E. Removing the seam changes
this score by at most one. For each pair use separate binary words
\[
  Z^+_{ij}=M_i\oplus M_j,\qquad Z^-_{ij}=M_i\oplus N_j,\qquad
  R_i=Z^-_{ii}.
\]
Each of the two comparison scores is symmetric in i and j, using
reversal for the second.

**Theorem.** Choose either sign \(\sigma\), possibly depending on n.
For a uniform ordered pair of distinct internal edges, the following
bound suffices for deterministic subexponential counting from n alone.
\[
 \mathbb E_{i\ne j}\left[
     \log E(Z^\sigma_{ij})+
     \min\{\log E(R_i),\log E(Z^{-\sigma}_{ij})\}\right]=o(n).     \tag{1}
\]
For example any of the following three pairs of tests suffice, with
each score having sublinear average logarithm.

* Ordinary XOR and reflected XOR at distinct edges. This allows
  every comparison of an edge with its own reflection to be omitted.
* Ordinary XOR at distinct edges and the XOR with each edge's own
  reflection.
* Reflected XOR at distinct edges and the XOR with each edge's own
  reflection. All comparisons can use opposite directions of time.

The second choice strengthens the
[ordinary mask pair test](rank-mask-bidirectional.md) to one bit
per reading. The choices in the minimum may vary across pairs.
No growth estimate in (1) is assumed by the algorithm, and proving
one on the packed laps remains open.

For \(4\le m\le n/20\) let \(L_m\) be the **sum** of the
expression inside the expectation over ordered internal pairs at
distance at least m. Then
\[
       \log\max_h E(x_h)=O\big(m\log(2n/m)+L_m/m^2\big).          \tag{2}
\]
In particular no nearby readings enter this bound.

## Recovering an individual score

Write \(M_a^\sigma(t)=M_a(\sigma t)\). We first need just
the comparisons with the chosen sign. Fix an edge i and take
three more edges \(a<b<z\) distinct from i. Let H be the maximum
of the scores of
\[
                 Z^\sigma_{ba},\ Z^\sigma_{ia},\ Z^\sigma_{ib},
                 \ Z^\sigma_{za},\ Z^\sigma_{zb}.
\]
The last two are needed only for \(\sigma=-\). Then
\[
                 E(M_i)\le\operatorname{poly}\left(
                           n,H,\binom{n+b}b\right).             \tag{3}
\]

First bound \(E(M_b)\). A prefix \(x_0,\ldots,x_{b-1}\)
determines \(M_a\) right now, and can be advanced by the ordinary
[inverse strip update](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
given the one bit \(M_b\). For the plus sign \(Z^+_{ba}\)
therefore suffices with the initial prefix, which costs at most
\(C=\binom{n+b}b\) choices.

For the minus sign give also the first n bits of \(N_a\).
Then \(Z^-_{ba}\) gives the first n bits of \(M_b\) or as many
as requested. From offset n onward, at current tick t we have
already computed the mass \(P_a\) strictly before a through t.
The [threshold identity](rank-clock-waves.md#one-comparison)
\[
            [P_a(-v)\ge h]=[P_a(v-n+h)\ge h],
                 \qquad 1\le h\le n
\]
gives \(P_a(-t)\) and \(P_a(-t+1)\) using \(v=t,t-1\).
All queries are between \(t-n\) and t. Thus we know
\(N_a(t)=[P_a(-t+1)=P_a(-t)+1]\) before the next update.
Read \(M_b(t)\) by XOR and continue.

The first n bits of \(N_a\) cost at most \(C(nH)^2\) choices.
Indeed give n bits each of \(Z^-_{za}, Z^-_{zb}\). Their XOR
is \(N_a\oplus N_b\). Read this n-word backwards from an initial
prefix at the negated last tick. This is precisely the plus-sign
calculation, so it supplies both reflected words. Multiplying the
two factor counts is harmless at this **short** length. We obtain
\(E(M_b)\le C^2 n^2 H^3\) for either sign.

Consequently \(E(M_a^\sigma,M_b^\sigma)\le C E(M_b)\) by
ordinary prefix replay and reversal. In particular we have a
bound for its XOR. Now take
\[
            Z^\sigma_{ia},\quad Z^\sigma_{ib},\quad
            M_a^\sigma\oplus M_b^\sigma .
\]
Each bit is the XOR of the other two. The
[first disagreement bound](rank-block-breaks.md#counting-first-disagreements)
bounds the joint score by a fixed polynomial in the largest
individual score. A joint factor supplies \(M_a^\sigma\) by
the plus-sign prefix calculation in the appropriate direction
with another C choices, and hence supplies \(M_i\). This proves (3).

From now on any one available XOR score, together with the
two individual scores, bounds the corresponding joint score
polynomially by the same first disagreement argument. This
applies also to \(R_i\) since \(E(N_i)=E(M_i)\).

## Using the cheaper reflected comparisons

Fix a target site h. Use three groups of internal edges
\[
                A=\{l-2,l-1,l\},\qquad \{s\},\qquad \{r\}
                       \quad (3\le l<s\le h<r<n).
\]
The case \(r=n\) omits its group and uses zero exterior flux.
For every edge i in the groups use both vertices \(M_i,N_i\).
In a graph on these words put the following links.

1. For all pairs of edges from different groups use the primary
   comparisons of sign \(\sigma\). A plus comparison links
   \(M_i,M_j\) and \(N_i,N_j\). A minus comparison links
   \(M_i,N_j\) and \(N_i,M_j\).
2. For each i choose \(j=s\) when \(i\in A\), and \(j=l\)
   otherwise. If \(E(R_i)\le E(Z^{-\sigma}_{ij})\), link
   \(M_i,N_i\). Otherwise add the comparisons of the opposite
   sign between i and j, giving both signs there.

Each link represents a **joint** score bounded using (3) and
the indicated XOR. Here are the reconstructions from a vertex
and its neighbors, as required by the
[graph bound](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph).

* With an own-reflection link, take the time direction of
  the primary neighbors. Both directions at the central edge
  are available, giving its flux. For a left center replay
  forwards from that edge with the right mask. For a right
  center replay backwards from its flux using the three
  masks on A.
* With both signs to j, we have the two masks at j. This edge
  is always on the left. Replay forwards from its flux.
  When the center is on the left take the time direction of
  the primary right neighbor. When the center is on the right
  take its own direction. In both cases the right mask in the
  chosen direction is available.

At \(r=n\) only forward replay is needed. The
[two directions of replay](rank-mask-bidirectional.md#four-edges-in-two-directions)
allow \(2n+4\) ticks of margin on either side to restore ordinary
time, with at most \(2(n+1)\binom{n+r-l+2}{r-l+2}\) initial
choices. The graph has bounded size, so the resulting target
score is bounded by these choices times a fixed polynomial in
n and the largest link score.

## Averaging

Use independent uniform integers in
\[
  h-5m\le l<h-4m,\quad h-2m\le s<h-m,\quad h+1\le r\le h+m .
\]
When \(h+m\ge n\) fix \(r=n\) instead. When \(h<5m+3\)
use just the right mask, replaying directly from the head with
zero incoming flux. In this last case \(r<n\) and (3) bounds
its individual score. Each strip used has width \(O(m)\).

Each pair of positions in distinct groups is at distance at
least m and takes any prescribed pair with probability at most
\(1/m^2\). Thus the sum of the primary and selected supplementary
log-scores has expectation \(O(L_m/m^2)\). For (3) at each
required i choose a,b,z independently from
\[
                      [1,4m],\quad[6m+1,10m],\quad[12m+1,16m]
\]
respectively, deleting sites of distance less than m from i.
Each interval retains at least \(2m\) choices. The probability
for any prescribed pair in the five comparisons is
\(O(1/m^2)\), conditioning on i and using its marginal
probability \(1/m\) when needed. Thus the expected logarithm
of each H is also \(O(L_m/m^2)\).

All binomials cost \(O(m\log(2n/m))\) bits in total. Taking
logarithms and averaging in the preceding bounds proves (2).
Under (1) take \(m=\lfloor\delta n\rfloor\) for arbitrarily
small fixed \(\delta>0\). The upper limit of the largest
pile log-score divided by n is \(O(\delta\log(2/\delta))\),
proving sufficiency by the [site counter](local-history.md).

The [parity checks](test_rank_mask_xor.py) exercise the two
prefix computations and threshold lookups for 96 restarts
across widths 10, 16, 21 and 22. They also enumerate both
primary signs, both right boundary cases and every choice
of supplementary links. The [strip checks](test_rank_mask_bidirectional.py)
test the corresponding forward and backward replays.
