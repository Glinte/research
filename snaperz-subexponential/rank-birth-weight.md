# Where the excess collisions at the next cut come from

Use the [tail bits and masses](rank-birth-tail.md) \(W,Q\)
on the inverse packed lap. Each occupied episode has a birth
transition t, an entering pile h, a initial occupied ticks
without a left neighbor and b consecutive collisions through
its final tick \(e=t+a+b\). Call an episode selected if
\(a>0\), ordinary otherwise. Write \(d=b-h\) with either
sign and \(X=x_i(e)\) for the pile at the drop.

## A balance inside each episode

For an episode at i with \(1\le i<n-1\), put \(j=i+1\).
If site j is occupied on t, its current episode is selected.
Let \(E=\min(h_j,b_j)\) for that episode, zero if j is empty.
Then
\[
   d+X-1+\sum_{t<v<e}D_j(v)
                  =E+\sum_{t<v<e}W_j(v),                        \tag{1}
\]
where \(D_j\) is the magnitude of the negative charge on
a birth. Only ordinary births contribute D here.

Indeed write \(p=P_i(t)\). Since i is empty at t,
\(P_j(t+1)=P_j(t)=p\). If j is occupied, it has not yet
collided in its episode, since the first left collision
would force the left neighbor to persist until j drops.
It starts its collisions on \(t+1\). If j is empty, it
stays empty on \(t+1\). Thus \(Q_j(t+1)=p+E\).
On e site j is empty and
\[
                   Q_j(e)=P_i(e)+X=p+d-1+X.
\]
Telescope \(\Delta Q_j=W_j-D_j\). Any birth at j strictly
between t and e still has i occupied on its first row.

In particular choose **any collection** of positive episodes
at i and let U be the union of their open intervals \((t,e)\).
With \(\mathcal S\) the selected episodes at j whose first
collision is on one of the corresponding rows \(t+1\), we have
\[
 \sum_{\rm chosen} (d+X-1)+\sum_{v\in U}D_j(v)
          =\sum_{v\in U}W_j(v)
               +\sum_{\mathcal S}\min(h_j,b_j).                 \tag{2}
\]
The intervals are disjoint, and the first collision identifies
the episode on the left uniquely. The term \(X-1\) counts the
particles sent to the next site at the drop itself.

## Following individual ranks

There is a rank-preserving injection for the d units alone.
For each chosen episode at i take the ranks
\(p+1,\ldots,p+d\) returned by its marked collisions. At j
each of these ranks returns by a collision in \((t,e)\).
Indeed \(P_j(t+1)=p\), and when i returns rank r on tick u
we already have \(P_j(u)=r-1+x_i(u)\ge r\). Upward steps
have size one. Assign each rank to the first such crossing
at j, strictly before u.

The assigned collision is either marked at j or belongs to
the first E collisions of its initial selected episode.
For a later episode at j to return rank r without a mark,
its mass \(P_j\) just before its birth would have to be at
least r. That requires an earlier crossing. During the initial
selected episode precisely its first E collisions are unmarked.
Different ranks and different chosen episodes cannot use the
same collision.

Consequently for any rank set H, let \(M_i(H)\) count the
marked returns of its members per lap and \(L_i(H)\) the
unmarked returns of its members in selected episodes. Then
\[
            M_i(H)\le M_{i+1}(H)+L_{i+1}(H)
                    \le \sum_{j>i}L_j(H).                     \tag{3}
\]
The last site can have no marked return, since a collision
there is already a drop. In particular every marked return
can be followed strictly to the right and strictly earlier
in the same packed lap to an unmarked selected return of the
**same rank**. Starting from a fixed cut these paths stay
disjoint by injectivity at each step. The endpoints give
an obstruction to sparsity estimates based only on removing
ordinary repaid collisions. A selected episode can supply
several distinct ranks, and paths starting at different cuts
can share an endpoint.

Run [rank_birth_weight.py](rank_birth_weight.py) to check (1)
and the complete paths at every cut through packed width 30.
