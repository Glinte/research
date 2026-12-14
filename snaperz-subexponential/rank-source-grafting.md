# How far can isolation alone bound an individual profile?

Use the [long 01 intervals](rank-transfer-seeds.md) on the genuine
packed orbit at width n. For each such interval J write d for its length
and r for the width of its [closed Catalan segment](rank-factor-transfer.md#a-smaller-closed-orbit-behind-each-profile)
beginning at the observed site. Define
\[
              g_n=\max_J\min\{r,\log_2(d+1)\},
\]
taking zero for an empty list. Any selection of intervals works.

* The genuine individual factor ratio a satisfies \(a\le 4^{g_n}\).
  Thus \(g_n=o(n)\) suffices for this part of the counting criterion.
* Allow an arbitrary Catalan row in place of **only those r sites**
  at the entrance. The new trajectory is an ordinary orbit of the same
  width. It agrees everywhere outside the segment at the entrance and
  after each of the d sweeps. The 01 interval is still maximal, and at
  even packed widths one may insist on staying in the two even sectors.
* For the largest individual ratio \(a_*\) over these replacements,
  including the original, there are absolute positive constants c,C with
  \[
                     c g_n-C\le\log_2 a_*\le 2g_n .
  \]
  In particular \(a_*=\exp(o(n))\) **if and only if** \(g_n=o(n)\).

Thus an exponential duration on an extensive closed segment would
require some control on which interiors actually occur if the genuine
individual ratios are to be subexponential. The result leaves the
growth of \(g_n\) and a open. It preserves outside observations on the
given interval only. It makes no claim that a replaced row is packed
reachable.

## Exact replacement at both boundaries

Use ordinary time. At site h take 01 on the *output* rows at times
\(1,\ldots,d\), with both flanks different from 01. At each sweep
the gate on sites \(h-1,h\) must have received zero on the left,
since its left output was zero. Hence the suffix sweeps independently.
The input head at h must have been positive as a zero head would
stay zero. In particular at time zero site h is positive and site
\(h-1\) is positive by maximality.

On the time-zero suffix cut immediately before the first negative
prefix surplus, or take it all if there is none. Its total surplus is
nonpositive by the global Catalan inequalities. The retained row has
mass and length r, positive head and nonnegative prefix surpluses. If
there is a following site it is zero. Replace the row by any
\(V\in C_r\). The global row is still Catalan because the replacement
has balanced total and nonnegative prefix surpluses.

On an ordinary sweep of V its last pile is at most one. Against a
following zero the joining gate is therefore inert. This preserves the
zero and closes V on the right. Inductively all outside sites match
from time zero through d, while the segment at time t equals \(A^t V\).
In particular its width as defined by the cut is unchanged. At the
next sweep the left input to the gate at \(h-1,h\) must be positive
in the original trajectory, since otherwise the positive segment
head would again yield 01. That input is unchanged, and the gate
produces a positive left output for every right input. Its value
may differ. Thus the same two flanks delimit the interval. The
[inverse profile](rank-factor-transfer.md#the-exact-missing-information)
read backwards is exactly
\[
                  [(A^t V)_0=1],\qquad t=0,\ldots,d-1 .
\]

For an [even-sector](defect-front.md) trajectory inspect time one.
Site \(h-1\) is zero, and the segment ends before a real or virtual
zero. Any partial pair at the left of the segment contributes even
mass, and a partial pair at the right must contribute zero. Complete
pairs have even mass. Thus r is even. Choose V so that AV has the
same pairing as the original time-one segment. With a pair starting
at h its head is odd. With h second in its pair the head is positive
even and the last site must be zero. In either case all crossing
pairs remain good. The global time-one row belongs to the sector, so
the entire orbit does. One extra sweep of any even-sector V chooses
the desired phase because the sweeps exchange the sectors.

## The cost of the missing interior

The period on the segment is at most \(\operatorname{Cat}(r)\le 4^r\).
Each factor count is bounded both by this period and by d. This gives
the stated upper bound.

For the other direction fix a maximizing interval and set
\(q=\min(r,\log_2(d+1))\). Take q large and
\(s=\lfloor\delta q\rfloor\) for a sufficiently small absolute
\(\delta>0\). The [even-sector register](frontier-native.md) has
even width \(m=O(s)\), silent terminal cell, period
\(P=B(2^s-1)\) with \(B=\Theta(s)\), and at least \(2^{s-2}\)
length-B factors in its head-singleton word. Choose the constant so
that \(m\le r\) and \(2P\le d\), possible since \(d\ge 2^q-1\).

Fill the remaining \(r-m\) sites with singletons. Silence keeps
the register's head observations unchanged. When the even sectors
are required, initially use the aligned register phase with odd head.
Both parts have even width, so this concatenation is aligned.
Rotate the whole row once if needed for the prescribed pairing.
Whatever the phase, the d observations contain a full lap in the
original phase. Reversal preserves factor counts, hence
\[
                         a_*\ge 2^{s-2}/B .
\]
Taking logs proves the claim, increasing C to cover bounded q.

The [checks](rank_source_grafting_tests.py) replace closed segments on
packed laps and compare all outside sites, the two flanks, the profile
bits and the parity test.

    python3 -m unittest rank_source_grafting_tests
