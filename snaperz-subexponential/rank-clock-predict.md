# Predicting the last cut from the start of a quiet interval

Consider seven consecutive receiving sites \(l,\ldots,r=l+6\)
in inverse time. At site j use the [adjusted mass](rank-prefix-input.md)
\(m_j=P_j+y_j\), where \(P_j\) is the mass strictly before j,
and \(y_j\) counts the remaining collisions with the left neighbor
in this occupied run, including the current tick. Use zero on empty
ticks and one at a permanently occupied site. Thus \(S_j=[y_j>0]\)
indicates occupancy. A charge is a change in \(m_j\), possible
only at a birth. Put \(c_j=m_{j+1}-m_j\).

**Prediction theorem.** Suppose all seven masses are constant
from row A through row B. Their values and the seven counts
\(y_j(A)\) determine **every** \(P_r(t)\) on \([A,B]\).
The same prediction works for all B. The [predictor](rank_clock_predict.py)
takes constant work per row on integers of \(O(\log n)\) bits.

This strengthens the [seven-cut factor bound](rank-clock-quiet.md)
by allowing a fresh start at every charge with no ambiguity inside
the intervening gaps. Seven is sharp for this prediction with a
free left input. The [six-cut example](rank-clock-quiet.md#why-six-cuts-are-different-with-an-external-input)
starts XY and YX with the same piles and adjusted masses,
and the two collision words differ within those 24 ticks.

## A local rule for passing the prediction to the right

We have \(x_j=c_j+y_j-y_{j+1}\) and
\[
 y_{j+1}'=
 \begin{cases}
 y_{j+1} & y_j=0,\\
 y_{j+1}-1 & y_j>0,\ y_{j+1}>0,\\
 c_j+y_j-1 & y_j>0,\ y_{j+1}=0 .
 \end{cases}                                                     \tag{1}
\]
Here prime advances one tick. This is the adjusted terminal update
with no charge. Thus a prediction at k is needed only through
\(B-(r-k)\) to predict the last count through B. Subtract the last
count from \(m_r\) to obtain the output.

We give a source k in each case below. Use the first applicable
case. An occupied j drops exactly when its left neighbor is present
and its right neighbor absent. Once present the left neighbor stays
present through the drop. When j is empty, \(y_{j+1}=c_j\).
When \(c_j>0\), every empty tick at \(j+1\) is isolated since
\(x_j=c_j+y_j\) then forces \(y_j>0\) and \(x_j>1\).

* **Negative difference \(c_i<0\).** Site i cannot empty.
  Use (1) at \(k=i+1\) with \(y_i\) frozen at its starting
  value. We need its value only at ticks with \(y_{i+1}=0\).
  At such a tick before B, a left collision now or earlier
  in the interval would force a drop, impossible. Hence the
  count still has its initial value whenever it is needed.
* **\(c_i\le1,\ c_{i+1}=0\).** At \(k=i+2\) a positive
  count always decreases since \(x_{i+1}=y_{i+1}-y_k\ge0\).
  No new birth is possible. It would require \(y_{i+1}>1\)
  facing an empty k, forcing \(y_i>0\) by nonnegativity
  of \(x_i\). Then \(i+1\) drops with count greater than one,
  a contradiction.
* **\(c_{j-2}>0,\ c_{j-1}=d>0,\ c_j=e\ge0\).** Predict
  \(w=y_{j+1}\) together with \(S_j\). If j is empty, it is
  occupied next tick and w is unchanged. If occupied facing
  \(w>0\), it stays occupied and w decreases. At an occupied
  tick facing \(w=0\) it drops and resets w to e if its left
  neighbor is present. If absent, it stays occupied and resets
  w to \(e+d-1\), since then \(y_j=d\).

  At A the left support is given. Later the absent case
  requires j to be newly born. Indeed an empty \(j-1\) strictly
  after A comes from a drop there into an empty j, sending d.
  A new birth at j faces \(w=e\) by (1). Thus we need to
  decide absence only at a new birth with \(e=0\). In this
  case \(d>1\) by the preceding case. Every birth at j has
  pile at least d and hence count at least d, as it is
  uncharged. With its right neighbor empty it cannot drop
  immediately. Its left neighbor must be absent.

## Alternation and the end of the observation

In the remaining case there are five consecutive differences
\[
                      c,\ 0,\ e,\ 0,\ g
        \qquad(c,e\ge2,\ g>0)
\]
starting at i. Indeed the first five differences alternate and
if the first is zero the sixth must be positive. Predict at
\(k=i+2\) using \(S_{i+1}\) and \(y_k\) as in the last case
above. Use the actual left support at A. At all subsequent
discharges predict that \(i+1\) stays occupied, resetting the
count at k to \(c-1\).

To justify this rule, **a drop at \(i+1\) at \(t>A\) requires
\(t+3>B\)**. Suppose instead \(t+3\le B\).

1. At t the dropping count is one. It cannot have been born
   at t since the birth pile would be at least c. At \(t-1\)
   it could not have stayed at one since absence of i gives
   count c. Hence \(i+1\) took a collision without dropping,
   so k was occupied at \(t-1\). It drops then, sending e
   to \(k+1\).
2. Site k is empty at \(t,t+1,t+2\). The drop at \(i+1\)
   sends zero, then \(i+1\) is empty for one tick. Reborn
   at \(t+2\) with at least c particles, it sends a positive
   amount to k. Hence k is occupied at \(t+3\).
3. Throughout those three empty ticks at k, site \(k+1\)
   has count e, and the count at \(k+2\) starts at zero
   and decreases modulo e by (1). At \(t+3\) it must be
   \(e-1\). Indeed, once a left collision starts, a site
   with count e needs its right neighbor to stay occupied
   for exactly \(e-1\) more ticks counting the current tick.
   That neighbor collides throughout and so has exactly that
   count. This uses the definition of the count even when
   the actual drop lies beyond B.
4. Thus \(-3\equiv-1\pmod e\), forcing \(e=2\). But at
   \(t+1\), site \(k+2\) then has count one and collides
   with its left neighbor while facing \(y_{k+3}=g>0\).
   It cannot drop, a contradiction.

Consequently any error first enters the predicted count at k
strictly after \(B-2\). Since \(r-k\ge3\), (1) cannot transmit
it to the output by B. This proves prediction without needing to
know the length of the interval.

## A sparse reading on an arbitrary lap

Record a blank at t unless one of the seven adjusted masses
changes from \(t-1\) to t. At a change record the seven new masses
and counts. Equivalently record the new masses, \(P_l\), and
the six physical piles \(x_l,\ldots,x_{r-1}\) there. Call this word R.
For every length a, any given a-factor of R has at most
\((n+1)^{14}\) possible a-factors of \(P_r\) above it. Supply the
masses and counts on the initial row once. Restart the predictor
at each subsequent nonblank. In particular for the ordinary
factor ratio of [Local](local-history.md),
\[
                       g(P_r)\le(n+1)^{14}g(R).
\]
There is no factor per restart. This permits many charges on a lap
if their labeled histories compress. Choose cuts spaced \(o(n)\)
apart including the two exteriors, with every interior cut at
least seven. At each exterior take R to be constant. It suffices
to bound the **joint** score of the two R words at each consecutive
pair of cuts by \(\exp(o(n))\). The same proof with two initial
lists gives the joint boundary mass score at cost \((n+1)^{28}\).
Then [strip replay](rank-block-paths.md#propagating-a-bound)
and the site counter apply. No labels have to be supplied to
the counter. The growth of these scores remains open.

The [tests](test_rank_clock_predict.py) restart at every row on
all Catalan cycles of widths 8 through 10, and check the sparse
restarts on packed laps of widths 12, 16, 21, 22, 27 and 28.
