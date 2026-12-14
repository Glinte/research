# A short packed return forces a long final deletion run

Let \(p_n\) be the ordinary packed period and put \(h=p_n-n+1\).
Write \(H_n\) for the time to erase the all-one word by sweeping and
deleting a terminal one after each sweep. For \(n\ge5\) we have
\(h\ge H_n\) by the [canonical lower bound](erasure-front-counterexample.md).
Define r to be zero if the inequality is strict. In case of equality,
take r to be the length of the final run of consecutive deletions.

**Theorem.** For all n at least 5376, writing b for n modulo 64,

    p_n + r >= 3n + 243765 - 2b >= 3n + 243639.

Moreover, for m=n−5376>0,

    p_n + r > 3n + 243750 − 2b + log₂ m.

One may replace 243750 by 243760 for m≥16384.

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

## Using one whole spatial period as a queue

Use the [growing delay argument](clock-lift-growth.md). Write d_t
for the deletion record's spatial period at depth t and put

    K_t = 5376 + sum_(t_0 <= u < t) d_u.

For n>5376 take T to be the largest odd depth with K_T≤n−1.
Through T the eroder is nonempty and the deletion records from
width n onward are cyclic, at every depth from t_0 through T.
Measure the largest excess of idles over deletions since t_0 by

    S(t) = t−t_0 − 2(D_n(t)−D_n(t_0)),
    M = max_(t_0≤t≤T) S(t).

Then

    p_n + r ≥ 3n + 243764 − 2b + M.                          (2)

Indeed take a maximizing t. The last idle s comes no earlier
than t_0+1, and S decreases strictly after s through H_n if s<H_n.
Thus one can take t≤s. For t<s apply (1). For t=s apply it at t−1
and use a≥1 to cover the one-unit difference in S.

Let d_T=64 * 2^J. Follow the d_T singleton queues immediately
after width n, concatenating them together at every depth.
By the [queue composition rule](queue-cycles.md) this is a single
queue driven by the deletion record of width n. Its output agrees
with that input since n and n+d_T have matching records. Thus it
has width d_T throughout. At t_0 its contents are copies of V,
starting at the beginning of a copy, since there is just one
nonempty queue per 64 labels there. Its head starts at 16. The
drive after t_0 is paired. At any pair boundary t let h(t) be the
head and R(t) the sum of its reset heads since t_0. The
[head rule](clock-lift-records.md) gives

    S(t) = 16 − h(t) + R(t).

At each doubling level the whole queue consists of shallow primes
and its head is two. The [charge per doubling](clock-lift-growth.md#the-charge-at-doublings)
gives at least two in reset sum between consecutive such levels.
This applies to a whole period or several copies as it uses
only the first prime and the bound on initial arrival runs.
If J≥1, at the last such level we obtain

    M ≥ 14+2(J−1) = 12+2J.

### Keeping the final reset separate

Partition the depths t_0 through T into the J+1 successive ranges
of odd depths of constant period d=64 * 2^j. Write u_j for the
elapsed ticks from the first to the last odd depth of range j.
Each transition to a larger period uses a pair of ticks outside
these ranges. Include one more such pair after T for the failed
test K_(T+2)>n−1. Since each pair outside a range contributes at
most 3d to the period sum,

    m ≤ sum_(j=0)^J d (u_j+3).                                (3)

Within range j use just the first d singleton queues after n.
They also have equal input and output and constant width d
through the range. They form a nonempty prefix of the longer queue,
so the head and all reset times agree.

If the range contains a reset pair, cut immediately before its
last such pair. Write v for the elapsed time to this cut and
R_j for the reset sum within the range through the cut. In
particular R_j omits that final reset. Put C=max(M,14). The head
at the cut is two. Before the range there were j doublings, so the
earlier reset sum was at least 2(j−1). Consequently

    R_j ≤ C−12−2j.

When there is no reset in the range, put v=R_j=0. The same
inequality holds since C≥12+2J.

Over the first v ticks the [finite capacity bound](clock-lift-records.md#how-many-arrivals-can-one-queue-accept)
bounds the number of individual arrivals by

    2^(R_j/2) (2d+4) − R_j − d − 4.

The starting head is at most d and the duration at most that
head plus twice the arrivals plus R_j. Thus
v ≤ (4d+8) 2^(R_j/2) − d. After the omitted reset, or on the
entire range if there was none, there are at most 2d ticks.
Indeed a stage starting at head h without further resets grows
its first prime by one cell per arrival, leaving at most d−h
arrivals. Its duration is at most h+2(d−h). Including the
omitted pair gives

    u_j+3 ≤ (4d+8) 2^(R_j/2) + d + 5 ≤ 8d * 2^(R_j/2).

Insert this in (3) and sum over the ranges.

    m ≤ sum_(j=0)^J 8 * 2^(12+2j) * 2^(C/2−6−j)
      < 2^(10+C/2+J) ≤ 2^(4+C).

If M<14, no reset has occurred, since the head just before a
reset would be two. Also J=0, and the same stage argument gives
u_0≤128. Hence m≤64 * 131<16384 in this case. Thus M>log₂ m−14
always, and M>log₂ m−4 for m≥16384. Equation (2) proves the
claimed logarithmic correction. The [integer bound](carry_return_streak.py)
uses only the width, without locating a maximizing phase.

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
