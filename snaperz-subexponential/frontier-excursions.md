# Closing drifting orbits without Q

In the [triangular coordinates](frontier-rotation.md), take the
initial code of length m+2

    w = (2,A,0,A-2,A,...,A),      A>=2,

with m-2 trailing copies of A. The physical state is (1,) followed by
the decoded tail. Its width is m+3 and its mass is mA+2. The first
code zero stays at index two. In particular these cycles miss the
[Q section](frontier-corners.md), which requires w_0=0.

For m=4 or for m=6 with A congruent to two modulo four, the
[counter](frontier_excursions.py) computes the complete primitive lap
in polynomial bit cost in log(A+2). With A=4t+r and t>=5, its
formulas are as follows.

| m | r | Ordinary period | Terminal ones | Head-one returns |
| --- | --- | --- | --- | --- |
| 4 | 0 | 96t²+32t-56 | 24t-13 | 36t-24 |
| 4 | 1 | 1376t²+216t-1650 | 344t-278 | 516t-576 |
| 4 | 2 | 384t²-768 | 96t-132 | 144t-216 |
| 4 | 3 | 256t²+424t-14 | 64t+10 | 96t-9 |
| 6 | 2 | 288t²-464 | 72t-90 | 108t-144 |

These are complete laps through the low-coordinate region reached
after the first [arithmetic drift](frontier-contacts.md). The
coefficients depend strongly on the residue. For example, the ratio
of periods for m=4 and consecutive values 4t+1 and 4t tends to 43/3.

## Certificate

Write V for the section step. The [affine
executor](frontier_affine.py) extends to V by the inverse gate,
triangle and inverse triangle, all using the same fixed-low or
guarded-high branch tests as the forward sweep. The terminal count
is computed on the physical tail. At w=(a,v), test the terminal
of I K(v), then the injection sources J^j(0,K(v)) for 0<=j<=a,
using saturation for large j.

Each triple (h,u,v) in BLOCKS certifies h individual V steps
followed by q(t)=ut+v repetitions of a motif of length 3m/2.
Two individual steps finish every row. The respective numbers
of triples are 4, 44, 13, 9 and 7. A first pass suggests a
constant translation delta from the motif source x. A second
pass from x+j delta must end at x+(j+1)delta identically, with
all guards verified at j=0 and j=q(t)-1 for every t>=5.
Thus the jump to x+q(t)delta is exact.

At every proper intermediate phase the code is distinct from the
root. The verifier checks a sufficient witness on each strip.
Either a coordinate difference has strict sign throughout, or
two coordinate differences have constant nonzero sum. The former
uses both endpoints in j and a sign test on the slope in t.
A return to the ordinary root must be a V return. The symbolic
endpoint equals the root, proving primitivity.

Summing the affine clocks gives degree at most two, and the other
weights have degree at most one. Three formal evaluations determine
the table. The finitely many smaller values are handled by literal
section execution. Run `python -m unittest test_frontier_excursions`
to verify every row, ordinary primitive periods and large-mass tests.
