# Pairing the two terminal returns

The [diagonal portal test](peak-gap-portal.md) can be written as
an endpoint question for two explicit involutions on \(C_{n-2}\).
The same path gives the ordinary period and terminal count. Each
involution uses one return at width \(n-1\), one at mass \(n-1\)
and the other at mass \(n\). This reduces the width for the
queries. The current implementation pays for their actual sweeps.

## Terminal observations

Write \(d=n-2\ge1\). For \(v\in C_d\) let \(T_b v\) and \(s_b(v)\)
be the endpoint prefix and the first positive return time from
\(v\Vert(b)\) to terminal value \(b\) under \(A\). This is a
permutation by finiteness and invertibility. The case \(b=2\) uses
one unit of excess mass.

In the original width-\(n\) dynamics the section of interest has
exactly two forms,

\[
 L(v)=v\Vert(1,1),\qquad R(v)=v\Vert(2,0).
\]

These are precisely the changes of the terminal bit. A first one
after a zero requires a push from the previous cell. The suffix
bound of two units forces the resulting pair \((1,1)\). A first
zero after a one requires a pull, giving \((2,0)\). Conversely
the inverse gate at each of these pairs recovers the opposite
last bit, which no other inverse gate changes.

The first returns are

\[
 L(v)\longrightarrow R(T_1 v)\quad\text{in }s_1(v)\text{ sweeps},
 \qquad
 R(v)\longrightarrow L(T_2 v)\quad\text{in }s_2(v)\text{ sweeps}.
\]

Indeed until the first hit of the indicated terminal value in
the shorter width, the omitted gate has no effect, being fed
\((0,1)\) in the first case, or \((0,0)\) or \((1,0)\) in the
second. At the hit it performs exactly the displayed change.
All pre-sweep last bits through the return are one in the first
case and zero in the second.

## The involutions and the other endpoint

Use the [shorter reflection](reverse-erasure.md) \(E=D_d A_d^d\).
On the section \(v\Vert(b)\) in the shorter-width queries,
\(D_{d+1} A_{d+1}^d\) at mass \(d+b\) acts by
\(v\Vert(b)\mapsto E v\Vert(b)\). Indeed the first \(d\) particles
use the same times as in \(E\). Their first sweep agrees with
the isolated one because the first particle of the suffix has
the same site as the isolated sentinel. Each additional sweep
can lose at most the last matched rank. All later ranks are at
the final site since the first of them uses time zero and ranks
are ordered. Consequently

\[
 T_b E T_b=E,\qquad s_b(E T_b v)=s_b(v).
\]

Put \(o=O_d\), \(u=E o=U_d\). For either terminal value

\[
 T_b u=o,\qquad s_b(u)=2d+b-1.
\]

This is the root excursion in the shorter system. The inverse
ramp from its root reaches \(u\Vert(b)\) in \(d\) steps, with
earlier terminal values zero. The forward expansion reaches
\(o\Vert(b)\) in \(d+b-1\) steps, reaching \(b\) only at the end.

Now alternate the involutions in the given order, starting at \(o\).

| Layer | Update on \(C_d\) | Duration charged at input \(v\) |
|---|---|---|
| 1 | \(G=E T_1\) | \(s_1(v)\) |
| 2 | \(B=T_2 E\) | \(s_2(Ev)\) |

The first layer encodes the change \(L(v)\to R(T_1 v)\), storing
the latter label in reflected coordinates. The second undoes that
coordinate choice. A complete round is \(B G=T_2 T_1\).
Each update has the same duration in both directions. Also
\(B o=o\), with duration \(2n-3\) at this initial endpoint, and
\(G u=u\).

Stop on the first update fixing its input. The portal \(R(o)\)
belongs to the root orbit **exactly if** that update is layer 1
at the specific endpoint \(u\).

For the proof, the section dynamics on labelled vertices
\((L,v)\) and \((R,Ev)\) advances by one alternating update.
The first fixed update starts a retracing path back to the
initial endpoint. No earlier fixed update was skipped, and none
of the intervening edges repeats on the outward path. Indeed the
two involutions give each vertex at most one edge of each type
after removing the loops, and the start has only the first type
available. Thus if the first fixed update is at index \(j\), the
full section orbit has length \(2j\), including the loop at each
endpoint. This also covers both updates fixing the start.

The vertex of \(R(o)\) is \(u\) with the second update next.
Because \(G u=u\), reaching that labelled vertex requires the
first update to have just fixed \(u\). This proves the criterion.
The period is the sum of both endpoint durations and twice each
strictly traversed edge duration. Restrict that sum to layer 1
for the exact number of terminal-one visits. The usual parity
then gives the physical count.

## Implementation and scope

Run \(\texttt{python -m unittest peak_gap_portal_test}\).
The tests verify both shorter-width return identities on all
\(C_d\) through \(d=8\), and compare the endpoint, period,
terminal visits and number of section queries to ordinary
canonical laps through \(n=24\).

The function \(\texttt{pair_path(n)}\) in
[peak_gap_portal.py](peak_gap_portal.py) makes \(j\) return queries
and \(j+1\) reflections. If the queried durations sum to \(S\),
its current work is \(O(n S+n^2(j+1))\) coordinate operations.
The field \(\texttt{sweeps}\) reports \(S\), excluding the sweeps
inside the reflections. Neither the length of this path nor the
cost of its return queries has a subexponential bound here.
