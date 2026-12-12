# Counting a passage with one small coordinate at any residual width

Let \(s\ge4,d\ge1,q\ge0\), \(N=d+q\), and take the reduced
product
\[
 F=LS,\qquad S=A_s^q D_s,\qquad
 L=\mathrm{id}\oplus(D_{s-1} A_{s-1}^d).
\]
Its inputs \(x\) have width \(s\), mass \(M\ge s\), and prefix
sums at least their lengths. Use the shifted word \(y=x+o\)
where
\[
 o=(N-1,0^{s-2},d+s-2),\qquad
 R=(s-1)^2+N+\max_i o_i,\qquad T=R+s+5.
\]
Call a coordinate small when \(y_i<T\). The core consists
of the rows with at least two small coordinates.

**Theorem.** From any core point, the first positive core
return is computable in polynomial work in \(s,d+q,\log(M+2)\).
From any point with exactly one small coordinate, the first
arrival to the core or the entire primitive cycle without one
is computable in the same bound. The measurements include
the reduced update count and the sum of \(y_0+1\). For a
[kernel reduction](peak-gap-kernel.md) this sum is the
ordinary elapsed time. The two
[terminal counts](peak-gap-observe.md) with their shifted
clock origin are also included.

The algorithm sums a translation along each cycle of a
coordinate permutation separately. Their least common
multiple is never expanded. This avoids an exponential
cost even if the full permutation has large order.

## Consequence for root periods

At ordinary width \(k=K+s\) and mass \(m=K+M\) use any
certified kernel \(K\) with its prescribed \(d,q\).
The reduced root has all middle entries zero. The
[implementation](peak_gap_wide.py) computes the complete
ordinary period, terminal counts, full-gap mass and portal
distances by at most
\[
 \binom{s}{2}T^2\binom{M+s-3}{s-3}
\]
core queries. Indeed choose two small coordinates, their
values and the remaining composition of mass at most \(M\)
with its sum fixed by the chosen coordinates. This is an
upper bound, so overlaps are harmless. The count of full-gap
events needs only the core points, since an event has all
\(s-2\) middle entries zero. The opposite-head theorem
guarantees [uniqueness](peak-gap-center.md).

For fixed \(k\ge20\) choose \(K=16\). The query bound is
\(O_k(m^{k-19})\), with polynomial bit cost in \(\log(m+2)\)
per query. The ordinary period itself is \(O_k(m^{k-17})\).
Indeed the orbit misses the all-large interior described
below, so one small entry suffices to bound the number of
reduced states by \(O_k(m^{s-2})\). Each duration is
\(O_k(m)\). The [four-cell result](peak-gap-four-count.md)
gives the stronger binary-mass algorithm when \(s=4\).

The query bound remains exponential at growing diagonal
width. In particular with these thresholds the diagonal
itself has many small coordinates. This first-return
result does not resolve that case.

## Exact behavior with large coordinates

By the [gate displacement argument](peak-gap-four-count.md),
one ordinary sweep or injection permutes coordinate labels
and changes their values by at most one. A reflection \(D_i\)
permutes labels and changes them by at most \(\binom i2\)
by the saturated creation construction. Thus in shifted
coordinates one \(F\) update permutes labels and changes
each by at most \(R\).

Suppose some specified coordinates of \(y\) vary independently
over \([T,\infty)\), with all other coordinates fixed. The
output permutation and shifts are independent of the varying
coordinates. Indeed after undoing the offsets, such values
are at least \((s-1)^2+N+s+5\). They remain above all gate
and saturation tests. A varying input head to a reflection
is handled by saturated injection with a fresh zero, carrying
its residual directly into the last coordinate. All tests
on the remaining entries are fixed.

When every coordinate is large, \(F\) is right rotation of
\(y\). To see this, on large values the reflection sends
\[
 (a,x_1,\ldots,x_{s-2},e)
 \longmapsto
 (e+s-1,x_{s-2},\ldots,x_1,a-s+1).
\]
Induct by creation. Each injection propagates the new zero
one site right and sweeps the positive suffix. The first
pulled entry gains one, each interior entry gains back the
one it lost as head of the positive suffix, and the last
entry regains the \(s-2\) units lost in the smaller reflection.
This gives the formula including the two-cell base case.
The ordinary powers just transfer \(q\) and \(d\) units
from the respective first entries to the last. Substitution
gives the stated rotation. Thus the all-large region is
invariant, and so is its complement.

## A finite permutation of small-coordinate symbols

A one-small input fixes a symbol \((j,a)\) meaning
\(y_j=a<T\). All others are freely at least \(T\).
The prefix inequalities then hold whenever \(a\ge o_j+[j=0]\).
Every symbol has a fixed next symbol. More precisely, the
label from \(j\) must give a small output independent of
the other entries. Otherwise making all other entries
arbitrarily large would enter the invariant rotation region.
A previously large coordinate falling below \(T\) simultaneously
is precisely the event of entering the core.

The symbol map is injective. For two inputs giving the
same next symbol, prescribe the same enormous values in
the other output slots. Undoing their respective affine
permutations gives valid one-small preimages in both
symbols, contradicting invertibility unless they coincide.
Thus there is a symbol permutation on at most \(sT\) objects.

One evaluation per visited symbol gives its whole rule.
Use the prescribed value at \(j\), and \(4T(i+1)\) at
each \(i\ne j\). Only the output from \(j\) is below \(T\),
and rounding each other output to the nearest multiple
of \(4T\) recovers the originating label. The proven bound
\(R<T\) guarantees this decoding. Subtraction gives the
shifts, valid even on the last update into the core.

For the terminal readouts, there are at least three variable
large entries before the update. Throughout the explicit
injections and ordinary powers the transported large values
remain above \(s\). While a large head is being injected,
the other large labels remain distinct. Thus the terminal
maximum \(M-s+1\) cannot be attained, since at least \(s\)
units are off the terminal. The test for one is independent
of these large values. This includes the saturated injection
part, whose contribution depends only on whether the head
exceeds \(s\). Hence the probe gives the exact count of
ones for the whole symbol.

## Guarded sums without restoring every label

From one symbol, follow a single cycle of length \(l\le sT\).
Compose the affine rules formally through the whole cycle
regardless of intermediate thresholds. A lap sends the
coordinate at position \(i\) to position \(\pi(i)\) with
value increased by \(b_i\). It fixes the small position
with zero shift. Its duration sum is
\[
 c+\sum_i c_i y_i
\]
by transporting the first-coordinate clock through these
permutations. For each large position \(i\) let \(g_i\)
be \(T\) minus the minimum prefix displacement on that
label, including the initial zero and final displacement.
Set the small guard to zero. A lap stays outside the core
through its endpoint exactly when every input \(y_i\ge g_i\).

On a cycle of \(\pi\) of length \(h\) and net displacement
\(B\), fix any starting position \(i\) and follow its value.
For \(0\le r<h\), at the start of lap \(r+hu\) this value
is at \(\pi^r(i)\) and equals
\[
 v_r+u B,\qquad v_r=y_i+\sum_{j=0}^{r-1} b_{\pi^j(i)}.
\]
The guard for this position gives the first failure in
that progression by one integer division, or no failure.
The earliest failure over all positions and residues gives
the exact number of complete exterior laps. Sum the affine
clock over those laps by arithmetic progressions, and the
terminal-one counts by multiplication. The endpoint follows
from the same formula by division with remainder. Execute
at most \(l\) more actual updates to reach the core.

If no guard ever fails, all cycle drifts \(B\) are
nonnegative, hence all vanish by mass conservation. On
one cycle starting at \(i\), subtract
\(\sum_{j<r}b_{\pi^j(i)}\) from the coordinate at
\(\pi^r(i)\). In these coordinates the lap is an ordinary
rotation. Take the least rotation period of each resulting
word and their least common multiple. This is the least
number of symbol laps to restore the complete row. A return
must restore the small symbol, whose primitive period is
\(l\), so the count is primitive in original updates as
well. Sum over the common multiple by the same progressions.
Its bit length is \(O(s\log s)\).

For a core source, take one explicit update. If it leaves
the core, the no-failure case is impossible by invertibility.
The algorithm uses only polynomially many small-symbol
queries, arithmetic progression sums and direct updates,
and all quantities have polynomial bit length.

## Checks

Run `python -m unittest peak_gap_wide_test`. The tests cover
every symbol at five parameter triples, closed and exiting
exterior regimes, large passages with several decreasing
coordinates at widths five, seven and nine, and ordinary
readouts across multiple kernel choices.
