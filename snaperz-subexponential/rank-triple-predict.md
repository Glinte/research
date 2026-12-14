# Four cuts for triple occupancy, two at even width

Use inverse time, put \(S_i=[x_i>0]\), let \(P_i\) be the mass
strictly before i, and set
\[
 R_i=P_i+S_i,\qquad
 V_i=\Delta R_i=S_{i-1}S_iS_{i+1}
                   -(1-S_i)(x_{i-1}-2)_+ .
\]
This choice of the adjusted terminal count keeps just the
support. See also the [tail clock](rank-birth-tail.md).

**Theorem.** On cuts \(l,\ldots,r\) with \(1\le l\le r<n\),
give the initial R values and the simultaneous V readings
for K transitions. The following data suffice to determine
\(P_r\) through row K, with no lookahead.

* At arbitrary width use four cuts and the two initial bits
  \(S_{r-1},S_r\). The two exterior inputs may be open.
* On packed even laps use two cuts and just the initial
  \(S_r\). No phase bit is needed.

Both widths are minimal even if all the initial bits are
provided. For the four-cut lower bound on packed laps the
no-lookahead condition matters. On arbitrary Catalan cycles
even unlimited lookahead cannot reduce four to three.

## A difference must cross an occupied site

For \(l\le j<r\) set
\[
              G_j=R_{j+1}-R_j=x_j-S_j+S_{j+1}.
\]
An empty j forces \(G_j=S_{j+1}\). The
[inverse update](local-history.md#1-enough-local-information)
gives the V formula above and
\[
 S_{j+1}'=V_{j+1}+
    \begin{cases}
       G_j & S_{j+1}=0,\\
       1-S_j & S_{j+1}=1 .
    \end{cases}                                                \tag{1}
\]
Indeed \(P_{j+1}\) falls by \((x_j-1)_+\) in the first
case and rises by \(S_j\) in the second.

Compare two copies with common R histories. If they agree
at \(j+1\) and disagree there on the next row, then
\(S_{j+1}=1\) and \(S_j\) differs. Thus \(G_j=1\), and the
two piles at j are one and zero. The singleton has an empty
left neighbor, since otherwise \(V_j=1\) in just one copy.

At native even width this is already impossible. Every empty
site j has even \(R_j\). Indeed \(P_j\) is even when \(j+t\)
is odd, by summing the [alternating pairs](support-alphabet.md#two-ticks-at-even-width)
and the possible even head. For \(j+t\) even an empty j has
an empty predecessor, so \(P_j=P_{j-1}\) is again even.
In the singleton copy \(j+t\) must be odd because its left
neighbor is empty. Hence its \(R_j\) is odd, a contradiction.
This proves the two-cut claim by taking \(j=r-1\).
Explicitly when \(S_r=1\), the left site j is empty exactly
when \(G_j=1\), \(R_j\) is even and \(V_j\ne1\).

## The four-cut argument

Write the supplied cuts as \(i-1,i,i+1,i+2=r\).
Suppose the first disagreement at r is on row B. By (1),
\(S_r(B-1)=1\) and the copies disagree at \(i+1\) on
row \(B-1\). Take the **last** agreement there before B,
on row t. It exists by the initial data and \(t+1<B\).

In fact \(S_r(t+1)=1\). Throughout rows \(t+1,\ldots,B-1\)
the copies disagree at \(i+1\). If r were empty in this
interval, one copy would have an empty predecessor and keep
r empty for the next row. By agreement at r until \(B-1\)
this would contradict \(S_r(B-1)=1\).

Apply the difference observation at \(j=i\) on row t.
Site \(i+1\) is occupied, and the singleton i has an empty
left neighbor. This forces \(G_{i-1}=1\), with \(V_i=0\)
in both copies. Thus **both copies have i occupied on row
\(t+1\)**, by the two branches of (1). On that row r is
also occupied, so the disagreement at \(i+1\) makes
\(V_{i+1}=1\) in just one copy. This contradicts the supplied
reading, available since \(t+1<B\le K\).

One can therefore stream the prediction. Keep at most sixteen
possible support vectors on the four cuts. Require nonnegative
piles \(x_j=G_j+S_j-S_{j+1}\) of the stated support on the
first three sites. Exclude a rise at an empty last site.
Check the triple test \(V_j=1\) exactly on occupied
triples at the middle two sites, apply (1), and
allow either new leftmost bit. These checks suffice for the
comparison proof, so all surviving vectors agree on the last
bit. The cost is constant per tick on \(O(\log n)\)-bit words.

## Sharp examples

* On the inverse packed lap of width seven take offsets
  4 and 9 from the root and cuts 4 through 6. Both start
  with supports \(100\) and R equal to \((5,7,7)\). The
  next three rows all have R equal to \((5,6,7)\) in both
  copies. On the third row \(P_6\) is six versus seven.
* The inverse five-cycle through \((1,2,0,1,1)\) also
  contains \((2,1,0,1,1)\). Both start with supports
  \(011\) on cuts 2 through 4, with constant R equal to
  \((3,4,5)\) throughout the cycle. Three ticks later
  \(P_4\) is four versus five.
* On the packed width-four lap compare the root and offset
  two, \((2,0,2,0)\). Both start with empty terminal site,
  and \(R_3=4\) always. One tick later \(P_3\) differs.
  These starts even have the same phase.

The [check](rank-triple-predict.py) replays the examples and
tests the support-vector and native predictions on small laps.
