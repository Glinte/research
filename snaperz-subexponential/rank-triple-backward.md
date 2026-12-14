# One distance for reflected comparisons with a triple

Use inverse time rooted at the packed row, and write
\(S_i=[x_i>0]\), \(M_i=S_{i-1}S_i\) and
\(T_i=S_{i-1}S_iS_{i+1}\). Let E be cyclic factor score,
the maximum number of distinct length-k factors divided by k.
Here is a mixed test at both parities.

**Example of the criterion.** At ordinary pairs test the
binary words \(M_i(t)\oplus M_j(t)\). At a chosen scale m
the only additional words needed are
\[
                       M_i(t)\oplus T_{i+m}(-t).
\]
Thus one distance suffices for the reflected comparisons.
We give explicit bounds below. In particular average log-score
\(o(n)\) for each of the two kinds of words on uniform pairs
\(i<j\) suffices for subexponential counting. This leaves both
growth estimates open.

## Backwards with an adjusted boundary

Consider a strip \([l,r)\) with \(3\le l<r\le n\). Give the
final strip row and the three masks \(M_{l-2},M_{l-1},M_l\).
At the right cut take **any** adjustment Y that vanishes on
empty r. Give its final value and the increments
\[
              V_r=\Delta(P_r+Y),\qquad P_r=\sum_{v<r}x_v.
\]
Use Y zero at the exterior. These data allow backwards replay
including the actual right flux, with two extra initial mask
ticks and one final bit for a partial wait.

Indeed the [mask scan](rank-mask-bidirectional.md#replaying-a-strip-from-the-right)
supplies \(S_l\). Undo the input on the left by adding \(M_l\)
to the first new pile if \(S_l=1\), setting the pile to zero
otherwise. Apply the ordinary sweep to the strip alone. All
old piles are now known except the last, where the value z is
\[
 z=x_{r-1}-F_r,\qquad F_r=x_{r-1}(1-S_r)-S_{r-1}.
\]
Thus z zero means an empty last pile, z one means a positive
last pile facing a vacancy, and larger z means two positive
piles. In the middle case Y is zero. Since
\(V_r=-F_r+Y'-Y\) we obtain
\[
    F_r=\begin{cases}
         0 & z=0,\\
         Y'-V_r & z=1,\\
         -1 & z\ge2.
    \end{cases}
\]
Add \(F_r\) to z and continue with \(Y=Y'-V_r-F_r\).
No assumption on how Y evolves is needed.

In particular, take \(Y=S_r\). The [triple clock](rank-triple-stream.md#consequence-for-short-and-long-factors)
gives \(V_r\) from \(T_r\) and its reflection with one initial
mass and a linear margin. Thus even a right boundary given by
two triple readings can drive backwards replay. For \(Y=0\)
use the two readings of \(M_r\) by [edge replay](rank-spread-edges.md#the-two-exterior-edges-of-a-strip).
Forwards, an ordinary right mask suffices with the left flux,
and an ordinary right triple also suffices with the extra
initial support bit by [strip replay](rank-triple-stream.md#the-state).

## Quantitative test

Write \(X^\sigma(t)=X(\sigma t)\). Choose one primary sign
\(\sigma\in\{+1,-1\}\) and for \(1\le i<j<n\) put
\[
 \begin{aligned}
 A_{ij}&=\log E(M_i\oplus M_j^\sigma),\\
 H_i&=\log E(M_i\oplus M_i^-),\\
 B_{ij}&=\min\{\log E(M_i\oplus M_j^{-\sigma}),
                \log E(M_i\oplus T_j^{-\sigma}), H_i+H_j\}.
 \end{aligned}
\]
The three options in B can be chosen independently per pair.
For \(32\le m\le n/32\) let \(d=\lfloor m/4\rfloor\) and set
\[
 \begin{aligned}
 L_m&=\sum_{j-i\ge m/8} A_{ij},\\
 U_m&=\sum_{w\in\{d,m-d,m+d\}}\;\sum_{|j-i-w|\le2} A_{ij}+
      \sum_{j-i=m}(A_{ij}+B_{ij}).
 \end{aligned}
\]
Then the largest score D of any physical pile satisfies
\[
      \log D=O\left(m\log(2n/m)+L_m/m^2+U_m/m\right).          \tag{1}
\]
Consequently one sequence \(m=o(n)\) with \(L_m=o(nm^2)\)
and \(U_m=o(nm)\) suffices by the [site counter](local-history.md).
Alternatively it suffices that the uniform average of
\(A_{ij}+B_{ij}\) is \(o(n)\). Indeed average over m between
\(\delta n\) and \(2\delta n\) for any sufficiently small
fixed positive \(\delta\). Each pair enters U a bounded number
of times. Some m has \(U_m=o(n^2)\), and \(L_m=o(n^3)\).
Divide (1) by n and send \(\delta\) to zero.

## A graph with one right cut per left mask

Fix h at least \(2m\), choose \(d\le u<\lfloor m/2\rfloor\),
and take two groups of three left masks, ending at \(h-u\)
and \(h-u-d\). For each left mask at i use its own right
cut \(r=i+m\), replaced by the exterior when \(r\ge n\).
Every left index is at most h and every right cut exceeds h.

Use both time orientations of every left mask as vertices.
Join the two groups across all pairs by the primary sign.
This means linking orientation \(\tau\) at one end with
orientation \(\tau\sigma\) at the other, for both \(\tau\).

For each internal right cut put both orientations of W there
in the graph. Use \(W=T_r\) if choosing the second option
in \(B_{ir}\), and \(W=M_r\) otherwise. Join i to W by the
primary sign. With the first or second option join them also
by the other sign. With the third option link each of i and
r to its own reflection, and additionally link the right mask
by the primary sign to all three masks of the **other** left
group. These extra primary distances are \(m\pm d+e\) for
\(|e|\le2\).

Each vertex together with its neighbors now determines the
target up to initial or final data.

* A left center with its two links to W sees both right
  readings and all three masks of the other group in one
  orientation. Replay backwards in that orientation. For
  an exterior right cut use zero flux.
* A right center with its two links to i sees both readings
  at i and its own W. Replay forwards from i.
* With the two own-reflection links, the left center sees
  its own flux and one right mask, so can replay forwards.
  The right center sees its own flux and the three masks
  of the other group, so can replay backwards.

In each case retain a starting prefix mass at the cut giving
the flux. Thus the replay gives both \(P_h\) and \(P_{h+1}\)
in the chosen orientation. If reflected, use
[threshold retiming](rank-clock-waves.md#one-comparison) to
recover these in the ordinary orientation before subtraction.
Margins of \(4n+10\) on each side suffice, with at most
\(\operatorname{poly}(n)\binom{n+2m}{2m}\) choices of the
endpoint data.

## Charging the scores

For any used mask at j the [individual mask bound](rank-mask-xor.md#recovering-an-individual-score)
uses a bounded number of primary comparisons and the initial
data of a prefix of at most \(10m\) sites. As in that proof
choose the three auxiliary sites independently in
\([1,4m],[6m+1,10m],[12m+1,16m]\), excluding distance below m
from j. The primary scores used for one j thus have expected
sum of logarithms \(O(L_m/m^2)\), averaging also over u.
Indeed each j takes any value with probability \(O(1/m)\),
and each auxiliary interval retains at least \(2m\) choices.
For \(h<2m\) use the same bound at one uniform right mask
in \([2m+1,3m]\) and replay directly from the head.

Given individual scores and an XOR score, the
[first disagreement bound](rank-block-breaks.md#counting-first-disagreements)
bounds the joint score polynomially. Here we may first
obtain the joint score with a right mask on a primary link
and then replace it by the triple, since
\(T_r(t)=M_r(t)M_r(t+1)\). A hit continues exactly when
the right neighbor is present. This also supplies the
individual triple score needed on the opposite link.
Thus all link scores have the required bounds. Apply the
[neighborhood lemma](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph)
on this fixed-size graph and average over u. Each link has
probability \(O(1/m)\) of using any particular pair. The
binomials cost \(O(m\log(2n/m))\) in the logarithm.

Thus the primary links between groups or to other groups'
right masks cost \(O(U_m/m)\), as do all comparisons for
the matched pairs \((i,i+m)\). This proves (1).

The [tests](test_rank_triple_backward.py) check arbitrary
boundary adjustments on Catalan cycles through width nine,
the full backward scan using triple increments on packed
laps, and the [group placements](rank_triple_backward.py).

    python3 -m pytest -q test_rank_triple_backward.py
