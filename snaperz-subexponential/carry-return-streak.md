# A short packed return forces a long final deletion run

Let \(p_n\) be the ordinary packed period and put \(h=p_n-n+1\).
Write \(H_n\) for the time to erase the all-one word by sweeping and
deleting a terminal one after each sweep. For \(n\ge5\) we have
\(h\ge H_n\) by the [canonical lower bound](erasure-front-counterexample.md).
Define r to be zero if the inequality is strict. In case of equality,
take r to be the length of the final run of consecutive deletions.

**Theorem.** For all n at least 5376, writing b for n modulo 64,

    p_n + r >= 3n + 243765 - 2b >= 3n + 243639.

Moreover,

    p_n + r >= 3n + log_2 log_2 n - O(1).

Thus a period below 3n requires the packed return to coincide with
erasure, and a long consecutive run of deletions at the end. If
\(p_n-3n\) stays bounded above along an infinite subsequence, the
[internal peak gaps](peak-gap-runs.md) tend to infinity. Indeed each
such deletion run transfers to an internal gap at least one longer
at all sufficiently large widths, by taking the next strict rise of
the erasure time. The theorem leaves the growth of r open.

## Accounting at the last idle tick

Follow the [closed suffix](completion-from-deletion-code.md) beside the
eroding prefix of the ordinary trajectory from the all-one word. A
deletion prepends a singleton to the suffix and sweeps it. Call this
an arrival. Every other tick is idle for this input and just sweeps
the suffix, including after the eroder has emptied. The suffix starts
empty, and is the packed root of width n at time h.

An arrival into a nonempty suffix of head a gives head a+1, and its
inverse is unique. In particular removing the final r arrivals leaves
the packed root of width n-r at time s=h-r. Whenever a tick without
deletion occurred, tick s is the last idle tick. At time s-1 the head
must be one by the inverse sweep of a packed root.

Let \(D_n(t)\) count deletions through tick t. Suppose \(t<s\) and
\(D_n(t)>0\), and write a for the suffix head at t. From t to s-1
there are \(n-r-D_n(t)\) arrivals. Each idle can reduce the head by
at most one. Reaching head one therefore requires at least
\(n-r-D_n(t)+a-1\) idles before the last one. This proves

    h + r >= 2n + t - 2D_n(t) + a.                           (1)

The [64-cell window](erasure-window.md) gives \(D_n(t_0)=1276+b\)
at \(t_0=246317\), with residual prefix \(U\Vert V^j\) in its notation.
The next tick is idle. Both U and V sweep to a terminal zero, as one
can check directly on the two parts of the
[window certificate](results/erasure-window.json). Thus all boundaries
between them are inactive on that sweep. Using t=t_0 and a>=1 in
(1) proves the numerical estimate.

## Using arbitrarily late spatial doublings

Use the [growing delay argument](clock-lift-growth.md). Let t be a
doubling level after \(t_0\), so the spatial period \(d_t=64\cdot2^J\)
doubles on tick t+1. Define

    K_t = 5376 + sum_(t_0 <= u < t) d_u.

Take n>=K_t+1. The eroder of width n is still nonempty. Choose the
first index i>n whose singleton queue Q is nonempty at t and set
m=i-1. The cited argument gives the following facts.

* The queues between n and m are empty at t, so the two eroders
  have the same residual word. In particular \(D_n(t)\le D_m(t)\).
* Q receives the deletion bits of width m and survives through t.
  At \(t_0\) its head was 16 and \(D_m(t_0)=1339\).
* At t the head of Q is two. The sum R of its reset heads since
  \(t_0\) is at least \(2\lfloor J/2\rfloor\), by equation (5) there
  at the (J+1)-st doubling after the window.

Tick t is odd and the last two inputs to Q agree. They cannot both
be arrivals since these raise its positive head twice. Thus the
width-m bit at t is zero. So is the width-n bit. Through a singleton
queue empty at t an input one could only have passed unchanged,
since a nonempty queue receiving one cannot empty on that tick.

Consequently \(s\ge t\), and (1) at t-1 gives

    h + r >= 2n + t - 2D_n(t) >= 2n + t - 2D_m(t).

The head identity for Q is

    2 = 16 + 2(D_m(t)-1339) - (t-t_0) + R.

We obtain \(p_n+r\ge3n+243652+2\lfloor J/2\rfloor\).
Every dyadic period d occurs and its doubling level satisfies
\(t<(27/4)^{d/2}\) by the [bulk theorem](erasure-bulk.md).
Also \(K_t\le5376+td\). For all sufficiently large n one can
therefore take the largest power of two d at most
\(\tfrac12\log_2 n\), giving the claimed asymptotic estimate.

## What must happen just before a long final run

**Theorem.** If \(n\ge5376\) and \(r\ge65\), then

    r = 16 modulo 32.

The deletion record must end with

    0^2083 1^8 0^428 1^r.

In particular any [trace-preserving single omission](carry-return-trace.md)
at a rank m must have \(p_m=H_m+m-1\) and this ending at width m
with \(r\ge366193\). Indeed m would be a multiple of 32 above 5376
with \(p_m\le3m-122492\), so use \(b\le32\) in the first theorem.
The numerical restriction does not exclude all such endings.

### Reading a reversed deletion record on the ordinary trajectory

Assume \(h=H_n\). Let \(Y_t=A^t O_n\), where \(O_n\) is the all-one
word. After j steps of erasure let u be the remaining prefix and m
its width. Set \(t=h-j-m\), the number of idle ticks still to come.
The prefix of \(Y_t\) of width m is exactly

    E_m u,       E_m = D A^m.

Indeed u is a balanced prefix of \(Y_j\). By [reflection at a
cut](peak-gap-reflect.md) its image under \(E_m\) is a prefix of
\(D A^m Y_j=Y_t\), using \(D A^h O_n=O_n\).

Now traverse erasure **backwards**. Begin at the empty prefix of
\(Y_0\). Each step either appends a singleton to the prefix at the
same time or advances the time by one, keeping its width.

* A reversed deletion appends a singleton, by
  \(E_{m+1} I(u\Vert 1)=(E_m u)\Vert1\). This follows by the same
  reflection at the cut.
* A reversed idle advances the prefix by one ordinary sweep. It
  leaves a terminal zero in that prefix, since \(E_m I u=K_m u\)
  and the [contact reflection](reflection-bridge.md) \(K_m\)
  preserves the terminal bit. The word u ends in zero by the idle
  assumption.

The first r append operations occur at t=0. No other append is
allowed there. Thereafter the following calculation retains every
possible path. At time t, extend any current cut over any number
of consecutive following ones. Keep a cut m into time t+1 only
when the ordinary row at that time has zero at site m-1. This test
is sufficient for the isolated prefix sweep to end in zero since
a terminal one at the boundary can only stay positive. Thus every
retained cut remains balanced. The calculation never needs two
different histories at a single cut. Each extension ends in one,
while every prefix just advanced to a new time ends in zero.
Stripping trailing ones uniquely recovers the latter cut.

### A calculation on 32 starting cuts

Run through 2511 idle ticks, stopping before any appends at time
2511. There are enough idle ticks by the 64-cell window, which has
only \(1276+b\) deletions up to time 246317. The same window gave
an idle tick after 246317, so \(n-r\ge1276\).

The [calculation](carry_return_streak.py) at width 192 starts with
all cuts 65 through 96 at time zero. Only one path remains at the
end. Its starting cut was 80, its ending cut is 88 and all eight
extensions were at time 428. Over all tested branches the largest
displacement from the starting cut, even before testing the next
ordinary sweep, was 34.

To see why this covers all larger starting cuts, the same code checks
that the deletion times of widths 64 and 96 up to 2511 are exactly
436 through 443 in both cases. By [repeated tile insertion](erasure-bulk.md)
the eroder of every width \(64+32k\) at each such time has the form
\(U_t\Vert V_t^k\) with \(|U_t|\le64\), \(|V_t|=32\) and at most
eight deletions. The ordinary row of width n thus starts with this
word at \(k=\lfloor n/32\rfloor-2\). It covers at least n-39 cells.

Translate r into the range 65 through 96 by subtracting a multiple
of 32. The tested entries for both starting cuts lie in the repeated
part and agree by this translation. Indeed the smallest tested site
is at least 64 and, until any first discrepancy, testing a possible
extension reads at most 34 sites beyond the starting cut. Both
right margins suffice. This proves that the stated surviving path
is forced, giving the residue and terminal record in reverse order.

Run `python3 -m unittest carry_return_streak_test` to check the window's
idle tick, the head bound and reversed paths on small packed laps,
and the complete short calculation used for all larger cuts.
