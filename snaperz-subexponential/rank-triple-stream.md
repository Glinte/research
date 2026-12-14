# Sending the signed triple reading one site to the right

Use the [triple masses](rank-triple-predict.md) on inverse ticks,
\(S_i=[x_i>0]\), \(R_i=P_i+S_i\) and
\[
 V_i=\Delta R_i=T_i-D_i,\qquad
 T_i=S_{i-1}S_iS_{i+1},\qquad D_i=(1-S_i)(x_{i-1}-2)_+ .
\]
Here D refers to the depth-one [erasure](rank-birth-excursions.md).
For adjacent cuts \(i,j=i+1\), one counter reads \(V_i,T_j\)
and emits \(V_j\) with no delay. Its initial state needs just
\(x_i,S_j\). With the entire initial state omitted, **any two
outputs differ on at most three ticks**, independently of the
observation length and width. Three are necessary on the packed
lap at width 27.

In particular for a strip \([l,r)\) with \(l\ge4\), give
\[
          V_{l-3},\quad T_{l-2},\quad T_{l-1},\quad T_l,\quad T_r.
                                                               \tag{1}
\]
At even packed widths only \(V_{l-1},T_l,T_r\) are needed.
Use a constant zero for \(T_n\). These inputs for k ticks
determine the k-tick pile history on the strip up to
\(\operatorname{poly}(n)\binom{n+r-l}{r-l}\) choices. In
particular just **one** of the triples needs its reflection.
At \(l=0\) the single ordinary \(T_r\) suffices with the same
bound.

## The state

Put \(g=R_j-R_i=(x_i-1)_++S_j\). Keep g and, only if
\(g\ge2\), the bit \(S_j\). Denote the large states by
\(P_g\) when j is present and \(E_g\) when empty.
Write \(v=V_i,\ u=T_j\). The following table covers all
physical cases. Any subscript 0 or 1 means the corresponding
small state.

| State | Input | Next state | Output |
|---|---|---|---|
| 0 | \(v\le0,\ u=0\) | \(E_{-v}\) | 0 |
| 1 | \(v<0,\ u=0\) | \(P_{1-v}\) | 0 |
| 1 | \(v\ge0\) | \(P_{1+u-v}\) | u |
| \(P_g\) | \(u=1\) | \(P_{g+1-v}\) | 1 |
| \(P_g\) | \(u=0\) | \(E_{g-v}\) | 0 |
| \(E_g\) | \(v=u=0\) | 1 | \(1-g\) |

Indeed \(V_j=u-(1-S_j)(g-1)_+\) and \(g'=g+V_j-v\).
At zero, j stays empty. At one, a negative v forces i
empty and j present, so j stays present. The only other
way to leave one upwards is a triple at j, which also keeps
j present. In either large state i is occupied, forcing
\(v\ge0\). Present j then survives exactly at a triple,
and empty j receives g.

For (1), propagate through the first four cuts and apply
the [four-cut prediction](rank-triple-predict.md) to obtain
\(P_l\) from initial masses and supports. The native even
case takes one propagation step and the two-cut prediction.
For the right edge, keep \(S_r\) in addition to the physical
strip. If absent, r receives \((x_{r-1}-1)_+\). If present,
it stays occupied unless \(S_{r-1}=1\) and \(T_r=0\).
Thus the ordinary [strip update](rank-prefix-input.md#exact-evolution-on-a-strip)
uses just one extra initial bit. The exterior fluxes are zero.

## Three differing ticks

Run two copies on identical inputs. At a first different output
at least one is in an E state, forcing \((v,u)=(0,0)\).
This sends each E to one, each P to E and leaves both small
states fixed. Thus after the difference we have agreement,
one against E, or one against zero. One against E forces
another \((0,0)\) and then agreement.

One against zero can stay unchanged on \((0,0)\). Its first
other input has \(v=-d<0,\ u=0\). This gives \(P_{1+d}\)
against \(E_d\). For \(d\ge2\) two forced zero pairs leave
agreement after at most two differences. For \(d=1\) the
states are \(P_2\) and one. While \(u=1\) both stay positive
and the larger state remains at least two. On the first
\(u=0\) we must also consider \(v=1\), which can send the
smaller state back to zero.
More precisely, \((1,1)\) leaves \(P_2\) and one fixed.
Input \((0,1)\) gives \(P_3,P_2\). Two P states stay P
until the first zero u, which sends both to E or one,
with at least one E. The next input forces agreement.
From \(P_2\) and one, \((0,0)\) gives \(E_2\) and one.
The only remaining input \((1,0)\) returns to one against
zero with no output difference in this excursion. Repeating
such returns costs no differences, proving the bound.

For sharpness take \(i=19,\ j=20\) on the width-27 packed
lap at starts 446 and 1483. On the next four transitions
both copies have \(V_i=(0,-2,0,0)\) and \(T_j=0000\).
Their outputs are
\[
             (0,0,-1,0),\qquad (-1,0,0,-2).
\]
In particular, on an arbitrary length-K interval with e
differences in the paired inputs, outputs differ at most
\(4e+3\) times by splitting into agreeing stretches.

## Consequence for short and long factors

Write \(\bar T_i(t)=T_i(-t)\), so that
\(\bar T_i(t)=\bar W^1_i(t-2)\) in the erasure convention.
Since \(W^1_i(t+1)=T_i(t)\), the [clock scan](rank-birth-excursions.md#reflection-of-the-choices)
recovers \(V_i\) using \(T_i,\bar T_i\), one initial mass
and at most \(n+2\) extra ticks on each side.

Thus uniform subexponential cyclic factor score on the joint
words (1) with \(V_a\) replaced by \(T_a,\bar T_a\), for strips
of maximum width \(o(n)\) covering the row, suffices for
[subexponential counting](local-history.md). Only the binary
words on the ordinary clock are needed away from a. A
linear margin multiplies the factor ratio by at most
\(2n+5\). For any fixed length one can instead multiply
the individual factor counts at the enlarged length,
including the reflection by reversal. This latter operation
alone gives no bound on the full factor ratio.

The [counter](rank_triple_stream.py) and [tests](test_rank_triple_stream.py)
check all Catalan starts through width nine, packed starts
through width 24, the sharp example, and the pair graph
for every input length with counter capped at 25.

For an end-to-end reconstruction use `replay_strip` in the
same module. It takes the initial mass before a, initial
piles on \([a,r)\), the right support and one previous triple
at a. For k transitions supply the simultaneous triples at
a through l and at r, plus \(k+n\) reflected samples
\(T_a(-2-t)\) starting with the same t. It returns \(P_l\)
and all piles in \([l,r)\) on all \(k+1\) rows. The tests
include every eligible strip through width 13 and selected
strips through width 28, crossing the return and restarting
at other phases. Both versions use the same clock scan.

    python3 -m pytest -q test_rank_triple_stream.py
