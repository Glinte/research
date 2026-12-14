# Driving a prefix only at births of its last site

The [surplus read from either flux](rank-column-flux.md) has a
dynamical interpretation. It is the mass of an autonomous
prefix with one adjusted terminal pile, up to an additive
constant. Only births at that terminal can require an external
input, and births with matching arrival and overlap require
none. The reduction preserves **every interior pile at every
tick**, and also the terminal support.

## The input

Read inverse sweeps on any Catalan trajectory, with sites
numbered from zero. Write \(S_i=[x_i>0]\), \(M_i=S_{i-1}S_i\),
\(P_i=\sum_{v<i}x_v\), and use rightward flux
\[
 F_i=x_{i-1}(1-S_i)-S_{i-1},\qquad F_0=F_n=0 .
\]
Then \(P_i'=P_i-F_i\), and \(F_i=-1\) exactly on a collision.
Fix \(1\le r<n\). On each positive run \([g,e]\) of site r
write \(h=x_r(g)\) and \(b=\sum_{t=g}^e M_r(t)\).
Define the signed input
\[
 u_r(g-1)=b-h,\qquad u_r(t)=0\text{ at all other ticks}.
\]
This is the first difference \(B_r(t+1)-B_r(t)\) of the
[common word](rank-column-flux.md#values-before-and-after-each-run)
that changes at births. In particular either \(F_r\) or
\(F_{r+1}\) alone gives the input on a packed lap. The input
is defined on the true trajectory for a size bound. The
algorithm below does not need it in advance.

On an occupied tick t replace the pile at r by
\[
                  y_r(t)=\sum_{v=t}^e M_r(v)
\]
for the end e of this run. Use zero on empty ticks. Every
finite positive run ends with a collision. Indeed an occupied site
empties only with positive left neighbor and empty right
neighbor. A positive left neighbor persists as long as r
stays occupied, so from its first appearance the prefix mass
\(P_r\) grows every tick until this run ends. For a positive
run that never ends, the left neighbor would thus have to
stay empty forever. On a cycle this is possible for a site
isolated behind a permanent gap. In that case put \(y_r=1\)
and \(u_r=0\) throughout. The packed lap has no such sites.

For finite runs,
\[
   y_r(t)=r+B_r(t)-P_r(t),\qquad [y_r(t)>0]=S_r(t).
\]
The first equality also holds at empty ticks. In fact
\(r+B_r\) is the value of \(P_r\) on the first empty tick
after the run. In particular the modified prefix has mass at
most n and at least \(r+1\) on a packed lap.

## Exact evolution on a strip

For any \(0\le l\le r\) let
\[
           v(t)=(x_l(t),\ldots,x_{r-1}(t),y_r(t)).
\]
With I the inverse sweep **in isolation on this shorter word**
the recurrence is
\[
 \boxed{\quad v(t+1)=I(v(t))+F_l(t)e_{\rm first}
                                +u_r(t)e_{\rm last}.\quad}       \tag{1}
\]
Use both additions on the same coordinate if \(l=r\).
In particular \(l=0\) needs only \(u_r\). Wherever \(u_r=0\),
this modified full prefix evolves by the ordinary isolated
inverse sweep, even through arbitrarily many interactions at
the true right boundary.

To prove (1), every internal flux is unchanged since only the
support of the last pile is read from the right. At the last
pile we need \(y_r'=y_r+F_r+u_r\). While occupied the remaining
count decreases by the current collision bit. On an empty tick
with a birth the incoming flux h is changed to b. All other
empty ticks keep zero. On the permanently occupied exception
the incoming flux vanishes, as required.

Each step for given inputs is a partial injection, because
the inverse sweep is a permutation on each nonnegative mass
shell and the two additions are fixed. To go back subtract the
inputs then apply the forward sweep. Thus either endpoint row
and the two input words determine the whole strip. On the
packed lap a prefix starts at \((n,0,\ldots,0)\), and a strip
starting strictly to its right starts empty.

## A counting criterion

For words on the packed lap write g for the maximum number of
different length-k factors divided by k, without wrap and with
minimum one. For each strip of \(d=r-l+1\) sites, (1) gives
\[
 g(F_l,\ldots,F_r)\le
          {n+d\choose d}\,g(F_l,u_r).                            \tag{2}
\]
Indeed a strip row has total mass at most n, and its initial
choice for a k-tick input fixes all k-tick fluxes. The same
bound holds for the joint history of its true interior piles,
its last support and all these fluxes. No lookahead is needed.

Take any list of strips covering all consecutive pairs of
**physical sites**, for example by overlapping strips at
their endpoints. Include \(F_n=0\) for the terminal site.
With d the largest strip width and G the largest input-pair
ratio \(g(F_l,u_r)\) the [two-mask theorem](rank-local-pairs.md)
gives deterministic bit work
\[
              \operatorname{poly}\!\left(n,{n+d\choose d}G\right).
\]
This also follows directly from the
[occupancy counter](local-history.md), since the terminal
pile is its support. The counter starts with n and needs no
strip choices or lists of birth times. In particular an
\(o(n)\)-width cover with \(G=\exp(o(n))\) would suffice.
The growth bound is open.

At width two this is a characterization of the individual
occupancy bound, up to polynomials. Write
\[
       Q=\max_j g(x_j),\qquad
       T=\max_{0\le j<n-1} g(F_j,u_{j+1}).
\]
Take \(n\ge2\). Then
\[
               Q\le {n+2\choose 2}T,\qquad
               T\le 4(n+1)^2 Q.                                \tag{3}
\]
For the second inequality, a k-word of \(x_j\) has at most
four [right-support readings](local-history.md#1-enough-local-information).
These give \(F_{j+1}\). The occupancy difference equation
also gives \(F_j\) up to its last letter, with at most \(n+1\)
choices. Each positive \(F_{j+1}=h\) is followed by a run of
zeros, possibly empty, and then exactly b negative letters in
a row. These give \(u_{j+1}=b-h\) at that positive letter.
Only the last such b in the window can need extra data, with
at most n choices. This proves (3). The two-mask bound can
still be smaller than the occupancy bound.

## Checks

The [cycle checker](rank-prefix-input.py) gets the virtual
pile from future collisions on the actual rows, the left flux
from consecutive prefix masses, and the input independently
from the start and length of the collision overlap. It checks
(1) in both directions for every strip ending at \(r\ge1\),
including one-site strips. Use the inverse pair gates on a
shortened word. Its terminal pile can exceed one, so imposing
the terminal bound of a full Catalan word would lose mass.

| Sample | Rows | Births | Nonzero inputs | Strip transitions |
|---|---:|---:|---:|---:|
| All 826 cycles through width 10 | 23,713 | 33,098 | 18,350 | 1,185,928 |
| Packed laps through width 24 | 9,250 | 23,111 | 14,608 | 2,024,969 |

    python3 rank-prefix-input.py
