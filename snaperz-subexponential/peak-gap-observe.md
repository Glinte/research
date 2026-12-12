# Weighted terminal counts and portal distances

For ordinary width \(k\) and mass \(m\ge k\), write
\(\beta=m-k+1\). On the primitive root lap let \(V_\beta\)
count visits to maximum terminal occupancy \(\beta\) and
let \(V_1\) count visits to terminal occupancy one.

The [counter](peak_gap_observe.py) computes the period,
\(V_\beta,V_1\), maximum terminal mass at a full internal gap,
and the two distances below. The binary-mass cost is polynomial
in \(\log(m+2)\) for
\[
 2\le k\le14,\qquad 17\le k\le21.
\]
Use `observed_wall(k, m)`. Zero full-gap mass denotes absence.
A missing distance likewise denotes absence of the specified
portal.

## First portal arrival

Write
\[
 O=(1^{k-1},\beta),\qquad Z=(1^{k-2},\beta+1,0).
\]
If \(k\ge3\) and \(Z\) occurs on the root lap of period \(p\),
its distances from \(O\) and the root are respectively
\[
 (p-\beta)/2,\qquad (m-1+(p-\beta)/2)\bmod p .
\]
Indeed [the portal reflection](peak-gap-portal.md) puts
\(X=(k-1,0^{k-2},\beta)\) at phase \((p+\beta)/2\) and
\(Z\) another \(k-2\) steps later. Subtracting the phase
\(m-1\) of \(O\) gives the first expression, strictly between
zero and \(p\). There is exactly one occurrence per lap.
At \(k=2\), \(Z\) is the root itself and the distances are
one and zero.

For example, at \(k=12,m=23\) the ordinary period is 2808,
the terminal counts are \(V_{12}=22,V_1=463\), and the
distances are 1398 and 1420. At mass \(10^{18}+7\), widths
12 and 20 both have \(V_\beta=2\), with \(V_1\) respectively
1602316602316602269 and 371605052357583577. Neither has a
portal at that mass.

## Terminal tests along a kernel return

Take a [unimodal kernel](unimodal-return-kernels.md) of
width \(K\), and use the [reflected reduced
coordinates](peak-gap-kernel.md) \(x=(a,y)\) of length
\(s=k-K\) and mass \(M=m-K\). Let \(d=2K-1\), and \(q\)
be one less than the first terminal-one time of the
singleton kernel. In the case \(s\ge2\) write
\[
 z_0=D y,\qquad u=J^a(0,z_0)=D x,\qquad v=A^q u .
\]
Move the clock origin within each return forward by
\(K-1\) sweeps, just beyond the filling of the initial
pipeline. This preserves the totals over a full lap.
The new sequence of residual words whose last entries are
tested is
\[
 (J^t(0,z_0))_{0\le t<a},\qquad
 (A^t u)_{0\le t<q},\qquad
 (A^t v_{\rm tail})_{0\le t<d}.
\]
Indeed the final \(K\) collision sweeps and the first
\(K-1\) pipeline sweeps of the next return concatenate to
the last ordinary segment. The next reduced state is
\((v_0,D A^d v_{\rm tail})\), the same product \(LS\)
used for the period.

Explicitly test at most \(s-1\) injections. After that the
last entry is zero and increases by one each remaining
time. The extra pre-step values range from zero to \(a-s\),
so none equals \(\beta=M-s+1\), and exactly one equals
one if \(a>s\). Each ordinary segment is short at fixed
kernel. Its positive transport stretches have consecutive
terminal occupancies, allowing the same test by inequalities.

At \(s=1\) there is one reduced state with \(a=\beta\).
The terminal traces in the injection and subsequent phases
are \(0,\ldots,\beta-1\), followed by \(q+1\) occurrences
of \(\beta\) and then zeros until the next lap. Thus
\(V_\beta=q+1\), and \(V_1\) equals \(V_\beta\) for
\(\beta=1\) and one otherwise.

## Which visits need explicit processing?

Choose the largest certified kernel \(K<k\). At \(s=2,3\)
there are [at most six returns](peak-gap-kernel.md).
Widths 13 and 14 have \(s=5,6\). Their
[affine head-block certificates](peak-gap-center.md)
bound the number of head blocks for all sufficiently large
masses, hence also the number of visits to the kernel
section. The remaining small masses form fixed finite sets.
The same certificates settle absence of a full gap for
the larger \(s=1\) cases. Width 21 uses [its own affine trace](peak-gap-twentyone.md)
for all masses from 451 onward. The width-two gate is a direct
countdown with period \(m\), \(V_1=V_\beta=1\).

At \(s=4\), use the [two thresholds and translated
loops](peak-gap-four-count.md) with
\[
 N=d+q,\qquad T=3N+10,\qquad H=24N .
\]
These larger thresholds still satisfy the proof there.
In particular \(H-(2N+8)-12N\ge T\). They leave room for
the terminal tests inside one update.

Suppose two or more shifted coordinates are at least \(T\).
The corresponding unshifted values are at least \(2N+11\).
The two terminal counts in this update are independent of
their magnitudes. Indeed the reflection displacements before
the terminal readings total at most six, and the explicit
ordinary powers have \(N\) sweeps. Each of the large labels
therefore stays above three and can never test equal to one.
The fixed remaining labels and their order determine all
other tests for one, including the saturated injection rule.
During the injection part a large head still to be injected
is counted as a label off the terminal until saturation. Before
saturation at most three units have been removed from it.
Once saturation is reached any remaining injections feed
the terminal directly. A different large tail label is
among the earlier cells and stays there during injections.
Hence at every reading there are more than three units of
residual mass off the terminal, ruling out \(\beta=M-3\).
For a large head during the early injections include the
not-yet-injected units in that off-terminal count.

On an [exterior route](peak-gap-four.md), the occupied mode
thus determines both counts. Sum at most one explicit lap,
multiplying each phase by its multiplicity in the passage.
On a two-large core mode the initial update also has fixed
counts. For the entire first core return the resulting
counts are affine in the two large values, as the number
of complete exterior laps is affine on the chosen residue
and its exit phase is fixed. The same second-stage arithmetic
sum used for the period is therefore valid. The start of
each corner passage can be evaluated directly.

This also gives eventual quasipolynomials for both counts at
these walls by the previous branch argument. \(V_\beta\) is
bounded by the Catalan number of order \(k-1\), since a
maximum terminal forces a balanced prefix of length \(k-1\).
It is consequently eventually periodic. \(V_1\) contributes
only a bounded amount per reduced visit, giving degree at
most two.

Run `python -m unittest peak_gap_observe_test peak_gap_four_count_test`.
The visit tests compare 544 short ordinary laps and three
large compressed cases with literal reduced updates. The
fixed-width results leave growing-width canonical counting
open.
