# Ordinary mask pairs and reflection at one edge

Take the inverse packed lap of width n from the root, using
periodic time. Write \(S_i=[x_i>0]\), \(M_i=S_{i-1}S_i\)
and \(N_i(t)=M_i(-t)\), with zero exterior masks. Use g for
the largest distinct nonwrapping k-factor count divided by k
over positive k, with minimum one.

**Theorem.** Two average bounds suffice for subexponential
counting from n alone. Choose i uniformly among internal
edges and \(\{a,b\}\) uniformly among distinct internal pairs.
Require
\[
          \mathbb E[\log g(M_i,N_i)]=o(n),
     \qquad
          \mathbb E[\log g(M_a,M_b)]=o(n).                     \tag{1}
\]
There is **no comparison of opposite time directions at
distinct edges** in these hypotheses. The first test concerns
one edge and its own reflection. It is equivalent to using
the individual prefix mass \(P_i=\sum_{v<i}x_v\), since the
two masks give the flux with one initial mass and a margin
of \(n+1\) ticks by [edge replay](rank-spread-edges.md#the-two-exterior-edges-of-a-strip),
and conversely the mass gives the two masks with linear
margins by [threshold retiming](rank-clock-waves.md#one-comparison).
Both growth bounds are open. This leaves open whether the
second test alone suffices.

Only three distances are needed at any one scale. For
\(4\le m\le n/4\) and \(Q\ge1\) let
\[
\begin{aligned}
 B&=\#\{i:g(M_i,N_i)>Q\},\\
 D_m&=\#\{a<b:m+1\le b-a\le m+3,\ g(M_a,M_b)>Q\}.
\end{aligned}
\]
Use only internal edges. If \(4B+D_m<m\) then
\[
            \max_h g(x_h)
               \le\binom{n+2m+2}{2m+2}\operatorname{poly}(n,Q).
                                                                \tag{2}
\]
One such \(m=o(n)\) with \(\log Q=o(n)\) suffices.

## Replaying a strip from the right

Fix a strip \([l,r)\) with \(3\le l<r<n\).
Use the signed flux
\[
 F_i=x_{i-1}(1-S_i)-S_{i-1},\qquad
 x_i'=x_i+F_i-F_{i+1},\qquad P_i'=P_i-F_i.
\]
The [usual forward replay](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
needs just the initial strip row, \(F_l\) and \(M_r\). Indeed
the last pile gives \(F_r\) from \(M_r\).

**Backward replay** needs the final strip row, \(F_r\),
and the three ordinary masks
\[
                          M_{l-2},\ M_{l-1},\ M_l.
\]
Allow two extra ticks on the left and one bit for a partial
episode on the right. First recover \(S_l\) by
[scanning backwards](rank-gain.md#factor-bound).
At a start t of a run of \(M_l\), the
[positive wait test](rank-mask-marks.md#why-the-two-drops-work)
is
\[
       (1-M_l(t-2))
       (1-M_{l-2}(t-2)(1-M_{l-2}(t-1))).
\]
If set, fill in occupancy back from t up to, but excluding,
the preceding \(M_{l-1}\) hit. The tick before that birth
is a drop of the preceding site and it stays absent until t.
The extra bit records whether such a fill is in progress
at the right boundary.

Now undo one tick at a time. If \(S_l=1\), add \(M_l\) to
the first pile of the new row to undo the input \(F_l=-M_l\).
If \(S_l=0\), set that pile to zero, since the incoming flux
gave its entire new value. Apply the ordinary sweep to the
strip in isolation, then add \(F_r\) to the last pile.
Indeed the [inverse gates](rank-clock-return.md#why-independent-repetitions-suffice)
first subtract \(F_r\) at the right end, then act on the
strip alone and finally add \(F_l\) at the left. This proves
the backward reconstruction, including an empty left pile
receiving an unknown amount.

## A bound using neighborhoods in a graph

Use cyclic factor scores E, with \(g\le E\le g+1\).
Take a fixed finite undirected graph without isolated vertices,
with a periodic word at each vertex on the same ticks.
Suppose the joint score across each edge is at most F.
For each vertex v assume the following property.
Given the words at v and all its neighbors on
\([-d,k+d)\) relative to a start, at most C different k-factors
of a target Y are possible at that start. Then
\[
        E(Y)\le C(1+2d)(60F)^{e}(2F+1)^\Delta,                \tag{3}
\]
where e is the number of edges and \(\Delta\) the largest
degree.

Use the [pair cover](rank-charge-pairs.md#a-small-cover-of-pair-factors)
at length \(K=k+2d\), shifting starts back by d. That
argument groups starts in at most \((60F)^e\) ways by the
chosen factor and bin on each edge. At each vertex choose
any incident reference edge. Within one group take v with
the [largest local period](rank-charge-pairs.md#the-largest-local-period)
in its reference field. Fix the reference offset at v in K
ways, giving its own K-factor. For every neighbor w the proof
there uses only the edge \(vw\) and the two references.
If the period at v exceeds \(K/F\), there are at most
\(2F+1\) possible shifts to that edge. Otherwise the period
at w divided by the gcd of the two periods is at most F,
giving at most F possible residues in its reference field.
In both cases the K-factor at w has at most \(2F+1\) choices.
The argument therefore supplies the entire neighborhood in
\(K(2F+1)^\Delta\) ways. Multiplication by C and the group
count proves (3).

## Four edges in two directions

For \(l\le h<r\) take as vertices the eight words
\[
         M_a,\ N_a,\qquad a\in\{l-2,l-1,l,r\}.
\]
Connect the two readings of each edge. Connect \(M_r\) to
the three M readings on the left, and \(N_r\) to the three
N readings on the left. These last three pairs have the
same cyclic scores as the ordinary pairs by reversal.
There are ten edges and the largest degree is four.

Each neighborhood determines \(x_h\) up to initial data.
Work first in the time direction of the central vertex.
Its two readings of the same cut give the flux there from
one initial prefix mass with \(n+1\) ticks of lookahead.

* Centered at a left cut a, replay \([a,r)\) forwards using
  that flux and the right mask.
* Centered at r, replay \([l,r)\) backwards using that flux
  and the three left masks.

The central mass and the resulting strip piles give both
\(P_h\) and \(P_{h+1}\) at every reconstructed tick.
For a center \(M_a\), use the ordinary ticks of the target.
For a center \(N_a\), undo the reversal by running the same
calculation in increasing inverse time on the negated ticks.
To recover an ordinary mass \(P_i(t)\) test every threshold
\(1\le b\le n\) by
\[
                 [P_i(t)\ge b]=[P_i(-t-n+b)\ge b].
\]
Thus the reflected calculation needs at most n more ticks
before the negated target interval. Subtract the recovered
prefixes. Margins \(d=2n+4\) on both sides cover all these
operations in either orientation.

In (3) we can consequently take
\[
                 C=2(n+1)\binom{n+r-l+2}{r-l+2}.
\]
This pays for the scan bit, the central mass and an initial
or final row on at most \(r-l+2\) sites. Nothing assumes the
three left masks have a small **joint** score.

## Choosing the distances

Fix h and vary \(0\le x<m\). Take
\[
 l=\begin{cases}h-m+x& h\ge m+3,\\0&\text{otherwise},\end{cases}
 \qquad
 r=\begin{cases}h+1+x& h+m<n,\\n&\text{otherwise}.\end{cases}
\]
In the interior the four chosen cuts shift by x, so at
most \(4B\) shifts fail a reflection test. The three
ordinary comparisons have different distances
\(m+1,m+2,m+3\), so each exceptional pair forbids at most
one shift. This gives a choice with \(F\le Q+1\).

At \(l=0\) choose a good r and use just its ordinary mask
with zero left flux to replay the strip forwards. At \(r=n\)
choose a good l and use its two masks with zero right flux
to replay forwards. The two exterior cases cannot coincide.
Every strip used has width at most \(2m+2\), including
extension to a left cut \(l-2\). This proves (2).

Finally assume (1) and take \(Q=2^{\eta n}\) for fixed
\(\eta>0\). Then \(B=o(n)\) and only \(o(n^2)\) ordinary
pairs exceed Q. For small fixed \(\delta>0\) try the
integers \(\delta n\le m<2\delta n\). Each pair counts
at most three times, so some m has \(D_m=o(n)\). By (2)
the upper limit of the largest log-score divided by n
is \(O(\delta\log(2/\delta)+\eta)\). Send both constants
to zero and apply the [site counter](local-history.md).
The result includes the packed period, midpoint indicator
and pulse count at both parities.

## Checks

The [tests](test_rank_mask_bidirectional.py) give the decoder
access only to the central vertex and its neighbors inside the
stated margins. They reconstruct every internal strip with
\(l\ge3\) for each of the eight centers through width 13,
including the conversion of reversed answers by threshold
tests. They also restart the backward calculation across
the seam and at the [two long gaps](rank-gain.md#threshold-and-checks)
on the width-29 lap.

    python3 -m pytest -q test_rank_mask_bidirectional.py
