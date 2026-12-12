# Many cycles with periods of order \(n^{9/2}\)

For each \(k\ge0\), put \(n=(7\cdot16^k-4)/3\). The
[256-tick construction](divider-growth-clock.md) has a family
of exactly
\[
                  3^{n-1-24k}
\]
distinct divider cycles with its period and pulse count. This
is a lower bound on the number of cycles with those parameters.
All have period \(4\cdot2^{18k}\) in slots. Each gives a
distinct [physical erodible cycle](frontier-divider.md) at
width \(12(n+1)\), with ordinary period 56 times as large.
The [implementation](divider_growth_labels.py) indexes these
cycles, constructs representatives and recognizes any phase,
using polynomial time in \(n\).

## Independent labels

In the complete [paired expansion](divider-pairs.md) of \(r\)
digits, choose labels \(d_1=0\) and \(d_2,\ldots,d_r\) freely
from \(\{0,1,2\}\). The phase \(h\) ranges over \(0,1,2,3\).
The new orbit determines all its labels and the old orbit.
Indeed, decoding a state gives the labels, phase and old
state. A step advances only the phase unless it wraps, when it
also takes one old step. Thus one old orbit and one label list
give exactly one expanded orbit.

The last pulse at time \(t\) after expansion is the old pulse at
\(\lfloor(t+h+\sum d_i)/4\rfloor\). Compose four expansions
with offsets \(e_i=h_i+\sum d_{i,j}\), numbered from inside out
by \(i=0,1,2,3\). Then the last pulse at time \(t\) is
\[
 f\left(\left\lfloor\frac{t+E}{256}\right\rfloor\right),
 \qquad E=64e_0+16e_1+4e_2+e_3 ,
\]
where \(f\) is the original pulse. Choose phases zero, form the
expanded state, then move it back \(E\) slots. This aligns a
block boundary with time zero. Appending the usual twenty-digit
tail now gives exactly the same period and pulse formulas as
before. For one expanded orbit the 1,024 possible tail states
at a boundary all belong to **one** cycle, since an expanded
lap advances their index by the odd old count.

The expansions at widths \(r,2r,4r,8r\) have a total of
\(15r-4\) independent labels. Since the new width is \(16r+20\),
this gives the increase in width minus 24. Summing from a single
digit gives \(n-1-24k\) independent ternary choices. Distinct
choices stay on distinct orbits by projection to the expanded
prefix and unique decoding. The physical realization also
separates the cycles, since one can recover the slots and digits.

## Recognizing a phase

At each stage check that removing twenty digits leaves a positive
multiple of sixteen. Decode this prefix by four complete pair
compressions. This recovers the inner state, labels and phases,
and hence the offset \(E\). The observed state is \(E\bmod256\)
ticks into a block. Undo just that many steps on the removed
tail, using the current prefix pulse as constant input. Require
the result to be one of the 1,024 boundary states. Iterate on
the inner state until one digit remains.

These conditions suffice. Given the inner orbit and labels, the
prefix is on the orbit of the constructed expansion. At the
corresponding boundary, waiting any whole number of prefix laps
reaches every permitted tail state. The remaining partial block
is determined by its input pulse, so the observed whole state
is reached. A representative and this inverse use base-three
index digits in the order of the expansions, from least significant
to most significant, omitting the forced first labels.

Each stage takes \(O(r^2)\) small operations on a width proportional
to \(r\), including the shift by the offset and linear-size ternary
index arithmetic. Widths decrease geometrically under decoding.
The table of permissible tail states is constant in \(n\).

Run `python3 -m unittest test_divider_growth_labels`. The tests
compare full laps at width 36 and recognize inverse-time shifts at
width 596, where the period is \(2^{38}\) slots.
