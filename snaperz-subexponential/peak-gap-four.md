# Four residual cells at general fixed exponents

Let \(d\ge2,\ q\ge4,\ N=d+q\). Take a four-cell word
\(x=(a,b,c,e)\) of mass \(M\ge4\) whose prefix sums dominate
the prefix lengths. As in the [kernel reduction](peak-gap-kernel.md),
put
\[
 S=A^qD,\qquad L=D_{\rm tail}A_{\rm tail}^d,\qquad F=LS .
\]
Here \(L\) fixes \(a\), applying the indicated maps to
\((b,c,e)\). Assign duration \(a+N\) per \(F\) update.
For ordinary width \(K+4\), mass \(K+M\), the pairs
\[
 (K,d,q)=(4,7,5),\ (8,15,15),\ (16,31,435)
\]
give the first returns to the \(K\)-zero section in conjugate
coordinates. The root becomes \((M,0,0,0)\), and a full-gap
head on the section is precisely \((M-e,0,0,e)\) with \(e>0\).

This note gives a uniform version of the [eight-cell
controller](eight-prefix-four-controller.md) in the reflected
coordinates. There are just two possible nonzero transfers,
of sizes \(d+1\) and \(N+d+1\). The returned state and
accumulated duration for a passage between points with two
small coordinates need at most **37 explicit updates**,
independent of \(M,d,q\). Each of these updates can use
\(O(N)\) arithmetic operations by the defining small-width
sweeps and [binary-mass reflections](binary-mass-retiming.md).

## Rotation and the outer table

Write shifted coordinates
\[
 (A,B,C,E)=(a+N-1,b,c,e+d+2).
\]
Here capital \(A\) in coordinate tuples denotes a number.
The clock is \(A+1\). On the interior where all coordinates
are at least \(N\), the update is right rotation. Hence the
complement is invariant by bijectivity. Within that complement
take the core to be the points with at least two coordinates
below \(T=N+2\).

Outside the core exactly one coordinate is below \(N\).
Record this by a symbol such as \(B_s\) when \(B=s\).
The remaining coordinates are at least \(T\). The table
gives the shifted output, valid also for the update entering
the core.

| Input | Output |
|---|---|
| \(B_0\) | \((E,N-1,A-N,C+1)\) |
| \(B_1\) | \((E,d,A-d-1,C+2)\) |
| \(C_0\) | \((E+1,N-2,A-N+1,B)\) |
| \(C_1\) | \((E,A,1,B)\) |
| \(C_s,\ 2\le s\le d\) | \((E,d+1-s,A+s-d-2,B+s+1)\) |
| \(C_{d+1}\) | \((E,A,0,B+d+1)\) |
| \(E_{N-1}\) | \((C+N,0,A-1,B)\) |
| \(E_s,\ d+2\le s\le N-2\) | \((C+s+1,N+d-s-1,A+s-N-d,B)\) |
| Otherwise | \((E,A,B,C)\) |

For a derivation, in the unshifted input with \(a\ge3\),
write \(D(b,c,e)=(u,v,w)\), and let
\((v',w')\) be one ordinary pair gate on \((v,w)\).
[Creation](family-reversal.md) gives
\[
 D(a,b,c,e)=(u+1,v'+1,w'+1,a-3).
\]
For \(b,c\ge2\) this is \((e+3,c,b,a-3)\). For
\(a=1,2\) in the interior the analogous outputs are
\((e+3,0,c-1,b-1)\) and \((e+3,c,0,b-1)\).
After the first two sweeps of the power \(A^q\) all three
formulas agree as functions of \(a\). Ordinary sweeps with
positive middle entries just transfer units from a head
above one to the last entry. The resulting unshifted
\(S\)-outputs are the following.

| Input | \(Sx\) |
|---|---|
| \(B_0\) | \((e+3-q,c+1,a-1,q-3)\) |
| \(B_1\) | \((e+3-q,1,c,a+q-3)\) |
| \(C_0\) | \((e+4-q,b,a,q-4)\) |
| \(C_1\) | \((e+3-q,b,1,a+q-3)\) |
| \(E_s,\ h=N-1-s=0\) | \((c+1,0,b-1,a+q-3)\) |
| \(E_s,\ h=1\) | \((c,b,0,a+q-4)\) |
| \(E_s,\ h\ge2\) | \((c+1-h,b,a+e+1,h-2)\) |
| Otherwise, including the interior | \((e+3-q,c,b,a+q-3)\) |

In the \(E_s\) rows the first \(e+3\) sweeps reach
\((c+1,0,b-1,a+e)\). This leaves \(h\) sweeps. For
\(B_0,C_0\) one meets a head one in the first two sweeps,
with the positive middle entries restored by step four.

On the last three entries \((r,t,u)\) of these outputs,
\(L\) has the following table obtained by counting down the
first entry, then using the three-cell reflection.

| Condition | Unshifted output tail |
|---|---|
| \(r\ge d+2,\ t>0\) | \((u+d+2,t,r-d-2)\) |
| \(r\ge d+2,\ t=0\) | \((d+1,u+1,r-d-2)\) |
| \(r=d+1,\ t>0\) | \((u+d+2,0,t-1)\) |
| \(1\le r\le d,\ t\ge d+1\) | \((d+1-r,u+r,t+r-d-1)\) |
| \(r=0,\ t\ge d+1\) | \((0,u+d+1,t-d-1)\) |

These cases suffice for the displayed \(S\)-outputs.
Adding back the shifts proves the outer table and the interior
rotation.

## Repeated symbols

As long as the core has not been reached, the next symbol is
forced. Each rule permutes the three large coordinate labels
and adds constants. Restoring those labels gives the following
complete list of possibilities.

* From \(B_0\) the successive symbols are
  \(B_{N-1},C_{N-1},E_{N-1},B_0\). Four steps give
  \((E+N,0,A-N-1,C+1)\), so twelve restore the point.
  The symbol \(C_1\) is fixed with a three-cycle of labels.
* From \(B_s\) for \(2\le s\le d-1\), two steps give
  \((C,d+1-s,E+s-d-2,A+s+1)\) via \(C_s\).
  Another two give
  \((E+s-d-2,s,A,C+d+2-s)\).
  Twelve steps again restore the point.
* From \(B_1\), the symbols \(B_d,C_d,B_1\) give the return
  \((A-d-1,1,C,E+d+1)\).
* From \(B_{d+1}\) the next six symbols are
  \(C_{d+1},C_0,B_{N-2},C_{N-2},E_{N-2},B_{d+1}\).
  Put \(h=N+d+1\). The return is \((A+h,d+1,C-h,E)\).
* From \(B_s,\ d+2\le s\le N-3\), three steps via
  \(C_s,E_s\) give \((A+s+1,N+d-1-s,C+s-N-d,E)\).
  Another three give \((A+h,s,C-h,E)\).

The stated six- or twelve-step lengths are sufficient even
at a fixed value of the symbol reflection. The three- and
six-step translated laps have durations respectively
\[
 W+4,\qquad 2W+7-N-d,\qquad W=A+B+C+E,
\]
when started at the indicated \(B\) symbols. This follows by
summing first coordinates plus one. At any cyclic shift of
these routes one still has a translation of the same size
between two labels. The duration changes by a constant since
moving the starting phase by one replaces one clock by its
translate. In particular every translated lap from the same
mode costs the same at fixed mass.

## First return to the core

Take one explicit step from a core point. Until the next core
point, a route with zero displacement cannot complete a full
lap. That would give a closed exterior orbit entered from
outside, contradicting invertibility.

For a translated route of length \(m\), take two explicit laps,
stopping at the first core visit. If both succeed without
entering the core, let \(y_j\) be the successive rows starting
at the first exterior point \(y_0\). At intermediate position
\(j\) in lap \(k\) the coordinates are
\[
 y_{j+km}=y_j+k\Delta_j,\qquad \Delta_j=y_{j+m}-y_j.
\]
Use these affine formulas until one large coordinate first falls
below \(T\). Only the unique decreasing coordinate at each
position can do so. The number of full exterior laps is exactly
\[
 r=1+\min_{1\le j\le m,\ (\Delta_j)_i<0}
 \left\lfloor\frac{(y_j)_i-T}{-(\Delta_j)_i}\right\rfloor .
\]
The end is \(y_0+r\Delta_0\) and the duration is \(r\)
times one lap. Take at most \(m\) more updates to the core.
The upper bound \(1+3\cdot12\) counts every explicit update.

Run `python -m unittest peak_gap_four_test` to compare the
[implementation](peak_gap_four.py) with the two defining
reflections, including all outer symbols at the three kernel
pairs. The first-return formula leaves a core permutation
with a potentially large number of points.
