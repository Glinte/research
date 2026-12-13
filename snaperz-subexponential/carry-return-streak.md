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
