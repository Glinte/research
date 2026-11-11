# Two exact cubic-period families at seven cells

One residue class of the previous seven-cell passage now closes into a
complete cycle. For every q>=5 and A>=20 divisible by five, the primitive
ordinary period of

    Y=(1,2,0,2,4q,A,4),       M=4q+A+9,

and its terminal-one count are exactly

    p=(A/5+1)[q(M+12)+5],
    v=q(A+5)+1.                                             (1)

This is an exact counter for an unbounded family, evaluated with a bounded
number of operations on binary integers. It is not a complete seven-cell
solver or a growing-width canonical counter. These arbitrary-mass states
are not proved reachable from canonical roots.

The underlying result describes two disjoint families of full cycles.
Their induced map is conjugate to a decrement modulo an explicitly known
integer. No ordinary orbit or long section orbit needs enumeration.

Code: [seven_boundary_cycles.py](seven_boundary_cycles.py).
Unbounded proof certificate: [seven_boundary_certificate.py](seven_boundary_certificate.py).

## 1. Boundary first returns

Let Q be the broad physical section

    Q={(1,1,b,1,a,c,1): b,a,c>=0}.

Write K(q,a,c)=(1,1,4q-2,1,a,c,1), with q>=5. On the following guards,
the positive first Q return has the stated endpoint:

| Guard | New (a,c) |
| --- | --- |
| a>=7, c>=4 | (a-5,c+5) |
| a=2, c>=5 | (c-3,5) |
| a=3, c>=4 | (c-1,4) |

The parameter q stays fixed. With M=4q+a+c+2, every return costs

    elapsed=q(M+12)+5,     head-one returns=8q+2.             (2)

Its terminal-one count is 5q in the first row and 5q+1 in either reset
row. Counts use pre-sweep observations, including the source and excluding
the endpoint. These are genuine positive first Q returns; this assertion
is essential for the primitive-period conclusion below.

## 2. Proof of the first-return identities

As in the preceding work, T denotes the first return to physical head one.
It acts on a six-cell tail, and a T step from tail z takes z_0+1 ordinary
sweeps. The bounded injection formula computes T without iterating that
possibly large number of sweeps.

Put H(b,a,c,d)=(1,b,1,a,c,d) for a tail. For b=2 or b>=6, a>=2,
c>=4 and d>=5, eight T steps give

    H(b,a,c,d) -> H(b+4,a,c,d-4).                           (3)

Their ordinary clock is M+8. Their terminal-one count is five for d>=6
and four for d=5. There is no Q visit at any pre-state of these eight
T steps. The endpoint lies in Q exactly when d=5.

From the tail (1,b,1,a,c,1), with b>=18 and any of the three guards in
section 1, ten T steps give H(2,a',c',b-1), where (a',c') is the relevant
row of the table. The clock is

    M+b+15=2b+a+c+19.                                     (4)

The terminal count is six in the decrement row, seven in the reset rows.
No positive intermediate T state belongs to Q, and the endpoint is
outside Q. The new parameters always satisfy a'>=2 and c'>=4.

For b=4q-2, the new d is 4q-3. Apply (3) exactly q-1 times: q-2
applications with d>=9 and a final application with d=5. The tail becomes
(1,4q-2,1,a',c',1). The absence of earlier Q visits in (3)--(4), and
the fact that Q is contained in the head-one section, prove first-return
minimality even among ordinary states. Summing gives

    M+4q+13+(q-1)(M+8)=q(M+12)+5,
    10+8(q-1)=8q+2,
    6+5(q-2)+4=5q

with one extra terminal visit in the reset cases.

The certificate proves (3) separately for b=2/b>=6 and d=5/d>=6,
then proves the three ten-step bridges. Every branch is split by exact
integer equalities and inequalities on unbounded interval domains. It
checks every intermediate Q marker, endpoint, clock and terminal count.
The four drift certificates have 36,36,72,72 final boxes, and the three
bridges have 6,5,6. There is no finite replacement for an infinite bound.

## 3. Closing the cycles and proving primitivity

Fix q>=5, s>=0 and r in {2,3}. Consider the s+1 boundary states

    K(q, r+5j, 7-r+5(s-j)),        0<=j<=s.                (5)

Their common mass is M=4q+9+5s. For j>0 the decrement row sends j to
j-1; for j=0 the corresponding reset sends j to s. Thus the first-return
map is exactly j -> j-1 modulo s+1. The states in (5) are distinct, so
its primitive boundary period is s+1. Since each intervening passage
is a positive first Q return, the primitive ordinary period and count are

    p=(s+1)[q(M+12)+5],
    v=5q(s+1)+1,
    T returns=(s+1)(8q+2).                                (6)

There is exactly one reset per cycle. The two r values describe different
ordinary cycles: every Q visit has the same residue a mod 5, respectively
two or three. Different q values are also separated by their Q coordinate
b=4q-2. These disjointness statements follow from complete first-return
coverage, not just distinct starting points.

## 4. Reaching the boundary from the original channel

The [previous continuation](seven-channel-followup.md) reaches

    W=(1,1,B,4,3,4q,e),       q>=5, B>=12, 2<=e<=6.

Six T steps from W give H(2,e,B+7,4q-3), with clock B+4q+13 and
two terminal visits. A separate unbounded certificate checks that bridge
and the absence of an earlier Q visit. Apply (3) q-1 times. The first
Q entrance from W is therefore K(q,e,B+7), with

    elapsed=B+4q+13+(q-1)(M+8),
    terminal visits=5q-4,    T returns=8q-2.                (7)

For the original source Y with A divisible by five, its proved cubic
return has k=(A-15)/5, residue e=3, and B=5k+12=A-3. The preceding
continuation reaches W, and (7) then reaches K(q,3,A+4). This is (5)
at j=0 with s=A/5 and r=3. Since Y and this boundary root lie on the
same ordinary permutation cycle, (6) proves (1). The other four original
residue classes are not classified by this argument.

## 5. Verification, complexity and limitations

Seven tests verify all eight unbounded certificates, independently replay
207 positive boundary returns and 180 W-to-Q entrances, and compare
96 complete ordinary-cycle replays with (1) and (6). They also check
the boundary conjugacy and binary parameters with 1001 bits. The binary
controls evaluate proved identities; they do not simulate those orbits.

The [independent complete-cycle audit](seven_boundary_audit.py) and
[saved results](results/seven-boundary-cycles.json) use 292,120 ordinary
sweeps and 1,752,720 local gates for the 96 replays. They check all 560
boundary states encountered and the predicted first boundary-root time
from each of 32 original channel sources. Thirteen source hashes identify
the implementation. All nineteen boundary, original channel and
continuation regression tests pass.

For example, Y=(1,2,0,2,20,20,4) has primitive period 1550 and 126
terminal-one visits; its first boundary-root visit is at time 876.
The binary control uses 1001-bit q and s and obtains a 3004-bit period.

The exact counter constructs the source, mass, period and count using a
bounded number of additions and multiplications. All results have
O(log(M+2)) bits, so the cost is polynomial in the bit length of the mass.
For q and s both proportional to M, these periods are Theta(M^3).
That long period does not prevent fast exact counting.

The user's delayed-checkpoint criterion is valid: if a distinct state
has first hitting time h on a cycle, then the primitive period is at least
h+1. If both states are proved canonical and h>=exp(cn), this gives the
same exponential lower bound on p_n. Both reachability and the first-hit
lower bound are needed. The present fixed-width families supply neither
an exponential canonical delay nor a canonical membership theorem.

The subsequent [reset compiler](seven-boundary-reset-rules.md) now proves
the first Q returns for all b>=18, a=4,5,6, c>=19. Its 49 residue rules
include the missing small-coordinate resets, but their targets leave
that source domain. It does not yet close another channel residue.

The remaining constructive targets are the four unclosed channel residue
classes, a complete seven-cell return construction, and a bound on how
that construction grows with width. Fixed-width formulas alone do not
establish the original exp(o(n)) counting objective.

```sh
python seven_boundary_certificate.py
python seven_boundary_audit.py
python -m unittest test_seven_boundary_cycles test_seven_cell_channel \
    test_seven_channel_followup -q
```
