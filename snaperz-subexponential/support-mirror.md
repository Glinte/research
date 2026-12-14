# Reading pile transfers from reflected supports

Let \(X(t)=I^t x\) be the inverse sweep on a Catalan row of width
\(n\). Put \(Y(a)=D X(a)=A^a D x\) using
[particle retiming](family-reversal.md#1-retiming-on-arbitrary-mass-shells).
Both times are integers. Write \(s_i,v_i\) for the supports in
\(X,Y\), with zero outside the row. Use the clocks

\[
 z_i(t)=t-\sum_{j=0}^i X_j(t),\qquad z_{-1}(t)=t.
\]

## What one edge sees

At edge \(i\), read the pair \((s_i,s_{i+1})\) at time \(t\).
It emits the following word of reflected pairs
\((v_i,v_{i+1})\) at times \(z_i(t)<a\le z_i(t+1)\).

| Input | Output |
|---|---|
| 00 | 00 |
| 01 | 01 |
| 11 | empty |
| 10 | 10 followed by \(X_i(t)-1\) copies of 11 |

This includes edges \(-1\) and \(n-1\). In particular erasing
11 from each side gives identical event lists. At **01** the
next support \(s_{i+2}(t)\) equals \(v_{i+2}(a)\) at the matching
event. At **10** the number of immediately following reflected
11s is exactly the amount sent to the empty neighbor.

To prove the rule, the [inverse update](local-history.md) gives
clock increments \(1,1,0,X_i(t)\) respectively. By particle
retiming, a positive pile at \(i,t\) contributes exactly the
interval

\[
                  z_i(t)<a\le z_{i-1}(t)                   \tag{1}
\]

to the reflected support at \(i\). Indeed particle \(j\) in
one-based order has reflected time \(a=t-j+1\). A reflected
site is positive on the union of its intervals.

**Interval rule.** For every nonempty (1), the reflected pair
at edge \(i\) is 10 on its first position and 11 on the rest.
First take an input 10. Then \(z_{i+1}(t)=z_i(t)\) and
\(z_{i+1}(t+1)=z_i(t)+1\). By monotonicity no interval at
site \(i+1\) can contain this first position, while its interval
from time \(t+1\) contains all the remaining positions. At
the terminal site the pile is a singleton. For input 11 the
lower endpoint stays fixed and the upper endpoint cannot
decrease, so it suffices to advance until a 10 occurs. The clock
cannot stay fixed forever since \(z_i(t)\ge t-n\).

At \(s_i=0\), the two clocks of (1) coincide and \(z_i\)
advances by one. The new position is absent from the reflected
support at \(i\) by monotonicity. If \(s_{i+1}=0\), its clock
also advances by one and the same absence holds there. Otherwise
its interval at \(t+1\) contains the new position. If the
third input bit is zero this is the first position of that
interval, while for a one it lies strictly after the first.
The interval rule proves the extra bit agreement at 01. The
same argument with the virtual left clock treats edge \(-1\).
The table follows. Its outputs concatenate without gaps or
overlaps since all clocks tend to both infinities.

Two useful consequences concern three sites \((L,S,U)\)
centered on site \(i\).

* Each 11 run of the reflected left pair \((L,S)\) follows
  a 10. On this run \(U\) is zero on the first symbol, one on
  all the others. Indeed this run is (1) at site \(i\) just
  after receiving a transfer.
* On any packed lap the chronological word of amounts sent at
  a given edge's 10 events, omitting all other ticks, has a
  grammar polynomial in \(n\) and the grammar size of that
  edge's support pairs. In fact \(D R_n=1^n=A^{n-1}R_n\)
  by the two ramps, so the reflected word is a cyclic shift
  of the reversal. Align its start at \(z_i(0)+1\) and
  retain the lengths of 11 runs after 10, including zero.
  Their lengths are below \(n\), so a finite scan with
  \(O(n)\) states suffices. Apply the scan to each grammar
  rule from each possible starting state. This statement
  concerns the amounts in order and leaves out their dates.
