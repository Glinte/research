# The complete weighted portal test at width 21

Let \(m\ge21\), with \(\beta=m-20\). The root orbit of the
ordinary 21-cell sweep contains
\[
 Z=(1^{19},\beta+1,0)
 \quad\Longleftrightarrow\quad m-8\mid432.
\]
At every hit put \(h=432/(m-8)\). The period, visits to
maximum terminal occupancy, visits to terminal one and
distance to \(Z\) from \(O=(1^{20},\beta)\) are
\[
 p=m+920,\qquad V_\beta=12h+38,\qquad V_1=2h+1,\qquad
 t_{O\to Z}=470.
\]

For every \(m\ge451\) there is a separate affine branch
\[
 p=790m+122370,\qquad V_\beta=12,\qquad V_1=3603
\]
with no wall-spanning internal gap. The
[weighted counter](peak_gap_observe.py) uses these latter
formulas on large masses and an explicit reduced lap on
the fixed finite interval below 451. This gives polynomial
cost in the bit length of the mass.

## Why the divisibility gives two section visits

Use the [16-zero kernel](peak-gap-kernel.md) with remaining
width five, \(M=m-16,\ q=435,\ d=31\), and the reflected
coordinates there. Denote the reduced root and the full-gap
candidate by
\[
 R_5=(M,0^4),\qquad X_5=(4,0^3,\beta).
\]
The two tails are stationary under the tail operations.
At width five the [ordinary period](peak-gap-portal.md)
is \(M+8\), and \(O_5=(1^4,\beta)\) reaches \(X_5\) after
three sweeps. Thus if \(m-8=M+8\) divides \(q-3=432\), the
first update \(S=A^qD\) exchanges \(R_5,X_5\). Both are
fixed by \(L\), so the reduced lap for \(LS\) has length
two. Its duration is \(M+4+2(d+q)=m+920\). The distance
follows from the [first-arrival formula](peak-gap-observe.md).

Every divisor giving a valid mass has \(\beta>1\).
Over each independent \(q\)-step part of a return, there
are \(h\) complete ordinary five-cell laps plus three sweeps.
Each lap gives six maximum visits and one visit to one.
The three additional sweeps from \(O_5\) contribute three
maximum tests. Those from \(D X_5=(1^3,\beta+1,0)\)
have terminal zero throughout. The initial injection part
of the \(R_5\) update contributes one test of one, and
its final \(d\) steps have constant terminal \(\beta\).
For \(X_5\) the four injection sources all have terminal
\(\beta\), and its final \(d\) sources have terminal zero.
The two visit sums follow.

## Large-mass certificate and the converse

At the base residual mass 435, verify the following finite
conditions on the 790 successive reduced sources, starting
at the root.

* The head is at least nine. Every source after the initial
  one has positive mass in the three middle cells.
* After reflection \(D\) the final entry is the former head
  less four. Tag this final entry. During each of the 435
  ordinary sweeps move the tag with the right input when
  pulled by a left singleton. Whenever the tag is a left
  input its value is at least two. At every complete row
  its value is at least five.
* After those sweeps the tag is at the head. The last of
  the 790 updates returns to the root. The summed duration
  and terminal counts are \(478660,12,3603\).

For any extra \(u\ge0\), place \(u\) more units at the head
of each source. By [injection saturation](binary-mass-retiming.md)
the reflection puts those units on the tagged entry. Each
gate comparison remains valid and the extra units follow
the tag. Thus the tail after the \(q\) sweeps is independent
of \(u\), and the last tail operation leaves the enlarged
head alone. This proves the lifted trace and its primitive
return with \(790u\) extra ticks. Since no new middle-cell
zeros become possible, the full gap is excluded.

For the terminal tests, the saturated injection range
already contains one at the base mass and cannot contain
the maximum. Earlier injection tests are on unchanged
entries below the maximum since the head is at least nine.
On the \(q\) sweeps a tagged terminal is at least five and
increases by the same \(u\) as \(\beta\). An untagged
terminal is unchanged and strictly below the base maximum
because the tag elsewhere is at least five. On the final
tail sweeps the enlarged head leaves a tail of unchanged
mass below the maximum. Thus both visit counts are fixed.

To check the remaining 430 masses, iterate the reduced
product \(LS\) to its first return and test for \(X_5\).
The positive masses are exactly
\[
 24,26,32,35,44,56,62,80,116,152,224,440 .
\]
This check takes 1209468 reduced steps in total with at
most 65189 at one mass. Together with the large branch
it proves the converse. Run `python peak_gap_twentyone.py`
for both [certificates](peak_gap_twentyone.py).
