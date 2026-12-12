# Matching lower excursions computes the upper last gap

Consider width \(n=d+1\ge3\), with one particle deleted to give
the lower ordinary sweep \(A=A_d\). Let \(r(y)\) be the zero-based
site of the last particle in the lower state \(y\in C_d\).
Write \([y,g]\) for the upper state obtained by putting the
deleted particle at \(r(y)+g\), where \(0\le g\le d-r(y)\).

A matched descent in the cyclic lower walk \(r\) runs from one
level \(L\) down and back to \(L\) for the first time. Give a
hold at \(L\) its own one-step interval. On a section defined
below the upper return uses **one** such match with two short
monotone flanks and a one-step change of lower state.
The largest last gap in this interval is one plus the depth of
the match. Its duration at the upper terminal is the length of
the match if \(L=d-1\), and zero otherwise.

This refines the [payload section](payload-sweep-surgery.md)
by cutting also at holds. It gives the period, exact terminal
count and maximum last gap along one path of two involutions.
One endpoint is explicit at each end of the proposed
[portal connection](peak-gap-portal.md). Constructing and
traversing the path still needs a bound.

## Lower edge matching

The lower walk changes by \(+1,0,-1\). Distinguish two sets
of states on all lower orbits.

* \(E\) contains the targets of nonrising edges, including holds.
* \(F\) contains the sources of nondecreasing edges, including holds.

In \(E\), the last two particles either coincide or are separated
by at least two sites. Indeed the inverse sweep moves the last
particle left exactly for a gap of one. When they coincide, it
moves right since there is room, corresponding to an incoming
descent. A gap of at least two gives an incoming hold.

Let \(\sigma\) advance from a member of \(E\) to the next member
of \(E\) along \(A\). Let \(\tau\) do the same on \(F\). Define
\(\mu:E\to F\) by pairing the incoming descent with the first
ascent back to the same level, taking the **source** of this
ascent. Pair the target of an incoming hold with the source of
that very hold. This is a bijection. At each level crossings down
and crossings back up alternate in cyclic order, giving the
unique matching in either direction.

Take the upper entry section \([y,1]\) for \(y\in E\). The next
exit \([w,0]\) with \(w\in F\) is given by
\[
 w=N(y)=\tau\mu\sigma y .
\]
To see this, project the [controlled
lift](controlled-peak-recursion.md) onto the lower walk. Let
\(\delta=r(Ay)-r(y)\). Except for \(g=0,\delta=+1\) the
projection follows \(A\). In those ordinary cases form
\(c=g-\delta\) and toggle zero and one in \(c\), leaving larger
values alone, to get the next gap. This is exactly the last
particle gate.

Starting at \([y,1]\), take the strictly rising steps until
the next nonrise. Each rise keeps gap one. Write \(L\) for
the level just before this nonrise. In the case of a descent
the upper particle stays at \(L+1\) until the matching ascent.
Indeed the lower walk stays strictly below \(L\) in between.
The matching ascent then gives \(c=1\) and the upper particle
joins the lower one at \(L\). A hold instead joins them in a
single step with the same \(c=1\). Subsequent strict descents
keep the gap zero until the next nondecreasing edge is about
to occur. This is precisely \(w\). No other entry or exit was
passed.

Let \(t\) be the number of edges from the nonrise through its
match inclusive, with \(t=1\) for a hold. Let \(l\) be the
lowest level on that interval. The upper cost, pre-step terminal
count and maximum last gap through this passage are
\[
 T=L-r(y)+t+L-r(w),\qquad V=t[L=d-1],\qquad G=1+L-l.
\]
At the exit there is one more step to the next entry.
For a hold the new lower state is \(A w\). For a rise it is
\(A w\) with the final push suppressed, moving its last particle
one site back. These give respectively an incoming hold and an
incoming descent. In both cases the upper gap is now one.
Denote this exit-to-entry map by \(M:F\to E\). This last step
starts with gap zero, so always contributes zero terminal visits.

## Reflected coordinates

Use the [contact reflection](reflection-bridge.md)
\(K_j=D_j A_j^{j-1}\), and write \(K=K_d\). This preserves the
last position and reverses time, hence exchanges \(E\) and \(F\).
The upper reflection \(D_n A_n^{d-1}\) acts by
\[
 [y,g]\longmapsto[Ky,\bar g],\qquad
 \bar 0=1,\quad \bar 1=0,\quad \bar g=g\quad(g\ge2).
\]
This follows from [splitting at particle \(d\)](peak-gap-reflect.md).
The two-unit suffix reflection exchanges a double pile with two
adjacent singletons, fixing a separated pair.

Consequently the section is a product \(J I\) of involutions on
\(E\), with
\[
 I=K N=\sigma^{-1} K\mu\sigma,\qquad J=M K .
\]
The conjugate form uses \(K\tau=\sigma^{-1}K\). Reversing a
matched walk interchanges the two monotone flanks and preserves
\(L,t,l\), so the three costs \(T,V,G\) of \(I\) agree in both
directions. The cost of \(J\) is a single step.

The latter operation needs just a smaller reflection. To write
\(y\in E\), project it in turn to \(z\in C_{d-1}\) and use the
same lifting convention \(y=[z,h]\), \(h=0\) or \(h\ge2\).
Then
\[
 J[z,h]=[K_{d-1}z,h].
\]
Indeed \(A K=D_d A_d^{d-2}\) reflects at the shared particle
\(d-1\), changing \(h=0\) to one and fixing \(h\ge2\). In the
former case \(M\) suppresses the push, restoring the zero.
In the latter there was a hold so no correction is needed.
In particular \(J\) fixes \(R_d\). Removing hold entries by
first return recovers the section just after each changed arrow
in the payload construction. On these entries \(h=0\), so its
one-step reflected crossing is exactly \(K_{d-1}\).

## Which match can give the full gap?

Start at \(R_d\), alternate \(I,J\), and stop at the first
fixed update. This counts from the upper state
\([R_d,1]=A_n R_n\) immediately after the known fixed \(J\)
at the root. The full lap uses that initial fixed update once,
each traversed nonfixed update twice and the final fixed update
once, as in the [two-layer path proof](peak-gap-pair.md).
Sum \(T,V\) with these multiplicities and take the maximum of
the \(G\)'s. Upper terminal parity gives the physical count.
The construction never asks for a full catalogue of lower cycles.

For a gap \(d\) it is necessary and sufficient that \(L=d-1\)
and \(l=0\). There is precisely one such matched descent across
the entire lower domain. It must pass through \(R_d\), the
only state at zero, and must start at the last visit to level
\(d-1\) before that root. By the root ramps this match has length
\(2(d-1)\) with its final ascent reaching \(O_d\). Let \(W\)
be the endpoint of the subsequent strict descent from \(O_d\),
allowing zero steps. By direct sweeps it is

| \(d\) | \(W\) | Additional descents \(s\) |
|---|---|---:|
| odd | \(O_d\) | 0 |
| \(2\bmod 4\) | \((2,0)^{d/2}\) | 1 |
| \(0\bmod 4\) | \((4,0,0,0)^{d/4}\) | 3 |

In the last row the first three sweeps yield repeated copies
of \(2020,1300,4000\). The next step goes up. In the second
row the rightmost \(20\) after sweeping the preceding four-cell
blocks goes up immediately as well.

The match is preserved by reflection about the lower root.
Thus the entry in \(E\) is precisely \(K W\), fixed by \(I\),
and this update has \(T=2(d-1+s)\), \(V=2(d-1)\), \(G=d\).
The portal is on the upper canonical lap **exactly when the
path stops on this particular fixed update**. This criterion
leaves the connectivity test open at growing odd widths.

## Cost and checks

The [literal constructor](peak_gap_match.py) uses one lower
sweep per edge of the passage and one extra to locate its end,
plus \(O(n^2)\) coordinate operations for each reflection.
The monotone flanks use at most \(2d-2\) steps together. The
middle needs at most one period of the actual lower cycle,
which may be a different cycle at each query. The algorithm
uses \(O(n)\) integers and does not provide a subexponential
bound.

Run `python -m unittest peak_gap_match_test`. Tests check all
entries through lower width nine against literal upper sweeps,
the portal match through lower width 69, and complete canonical
periods, terminal counts and last gaps through width 25.
