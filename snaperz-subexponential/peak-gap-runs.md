# How consecutive deletions and singleton runs force internal gaps

Use the [internal peak](peak-gap.md) \(M_n\) and the shared lower
bound \(B_n(T)\) defined there. All ranks are one-based, sites
zero-based. Here a run of \(h\) deletions means \(h\) consecutive
ordinary sweeps with a terminal one, deleting that one each time.

## An exact correspondence at balanced cuts

On any ordinary orbit at width \(n\ge2\), consider all its phases
\(x=u\Vert v\) at all balanced cuts, allowing \(u\) empty. Require
that \(v\) has at least two occupied sites. Write \(g(v)\) for the
distance from its head to its next occupied site, and \(d(u)\) for
the number of consecutive deletions from \(u\) before either
extinction or a step without deletion. Then

\[
 \max g(v)=1+\max d(u),
\]

provided the set is nonempty. On a canonical orbit the all-one
phase qualifies. Both sides are lower bounds on \(M_n\) after
the indicated addition. This tests gaps starting immediately
after a balanced cut. Other gaps may be larger.

To see one direction, each deletion sweeps a prepended one onto
the suffix. For \(v=(a)\Vert w\) this gives

\[
 A((1)\Vert v)=(a+1,0)\Vert A(w).
\]

After \(h=d(u)\) such sweeps the suffix is
\((a+h,0^h)\Vert A^h(w)\), and \(w\) had positive mass. Its gap
is exactly \(g(v)+h\), at the original rank \(|u|+a\). Indeed
an ordinary sweep preserves the site of the first unit in \(w\).

Conversely write \(v=(a,0^{g-1})\Vert w\) with \(w\) starting
positive. Balance implies \(a\ge g\). For \(g\ge2\) one inverse
sweep gives

\[
 I(u\Vert v)= K(u)\Vert (a-1,0^{g-2})\Vert I(w),
 \qquad K(u)=I(u\Vert(1)).
\]

This follows by the inert gates out of zero and the inverse gate
\((a,0)\mapsto(1,a-1)\). Repeat \(g-1\) times. The new balanced
prefix \(K^{g-1}(u)\) has at least \(g-1\) consecutive deletions
since \(G K\) is the identity. Its suffix still has particles
beyond its head. This proves equality.

## Transfer at every increase of the all-one erasure clock

Let \(H_k\) be the erasure time of \(O_k\). Suppose the trajectory
of \(O_k\) deletes on ticks \(s+1,\ldots,s+h\), where \(h\ge1\).
Write \(m=m_s(k)\) and \(b=\kappa_s(m+1)\), using the
[exposure thresholds](peak-gap.md). In \(G^s O_b\), take
\(i=m+a\) where \(a\) is the head at site \(m\), and let
\(g\) be the gap at rank \(i\), allowing the sentinel. Then

\[
 M_n\ \ge\ B_n(s+h)\ \ge\ g+h \qquad(n\ge\max(b,i+1)).
\]

Indeed \(G^s O_b\) has prefix \(G^s O_k\) followed by a nonempty
Catalan suffix with head \(a\). Over the next \(h\) sweeps, the
suffix receives a one at each tick. Even with terminal deletions in
the larger word it starts with \((a+h,0^h)\). Inductively the new
zero immediately after the head and the earlier zeros preceding
the residual tail all survive, since terminal deletion can remove
only a one. The first unit beyond these zeros remains in place or
is itself a deleted terminal one. In the latter case the sentinel
takes its place. Thus the gap at rank \(i\) grows by exactly one
on each tick and \(i\le m_{s+h}(b)\). Every stated width exposes
that gap internally.

In particular, if \(H_{k+1}>H_k\) then \(b=k+1\) for the whole
run. Equality of the two markers at time \(s<H_k\) would make their
remaining trajectories identical, contradicting the strict rise.
Thus, at **every** such rise, the longest deletion run of \(O_k\)
plus one is a lower bound for all \(M_n\) with \(n\ge k+2\).
This also applies to every earlier member of the same plateau
with that same width threshold, since the marker of \(k+1\) is
strictly beyond each earlier one.

For example \(O_{16}\) deletes on ticks 436 through 451 and
\(H_{32}>H_{31}=H_{16}\). At time 435 the markers are 16 for
widths 16 through 31 and 32 for width 32. The gap at rank 18
is two, starting at site 16. Thus all \(n\ge32\) have a gap of
18 at time 451. The theorem reduces one sufficient condition
for unbounded peaks to finding unbounded deletion runs. The
growth of the erasure times alone does not establish that condition.

## Reading a future gap in the current gap word

There is a second test with no balanced-cut requirement. Let
\(1^L\), \(L\ge1\), be a run of internal gaps followed by
\(z_i=g\ne1\). There are two possibilities.

* If \(g\ge2\), then after \(L\) inverse sweeps gap \(i\) is
  exactly \(g+L\).
* If \(g=0\), count the ones strictly to the right of \(i\) up
  to the next gap of size at least two, stopping at the end of
  the internal word if necessary. Call this count \(r\).
  After \(r+L\) inverse sweeps gap \(i+r\) is exactly \(L+1\).

For the first case, the inverse sweep applies the particle gates
right to left. At \(i\) it does nothing, then at \(i-1\) it sends
one unit to the right. Every one farther left in the run shifts
right by one position, so induction gives the result.

For the second, apply the [binary segment rule](frontier-birth.md).
In a binary segment containing the marked \(1^L0\), any remaining
one to its right causes the marked substring to shift one position
right. Each such sweep consumes the rightmost one of that segment,
possibly creating a new blocking gap immediately to its right.
The count to the new boundary decreases by exactly one. Once it
is zero the marked zero begins the terminal string of zeros in
the segment. The next inverse sweep makes it a two and leaves
\(L-1\) ones immediately before it. This reduces to the first case.

Hence any nonterminal run \(1^L\) in the internal gap word forces
\(M_n\ge L+1\) on the canonical orbit. The qualification matters
since \(O_n\) itself has a terminal run of length \(n-1\).

Run \(\texttt{python -m unittest peak_gap_test}\). The checks include
the two directions at every eligible balanced cut and both exact
gap predictions on all Catalan words through width nine. They
also check the transfer at the first erasure clock rises.
